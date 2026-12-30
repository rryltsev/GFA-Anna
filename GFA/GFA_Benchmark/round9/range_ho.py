"""Exploratory position uncertainty after the 16-model test. No new phase identifications."""
from round9.ho import *
from gfa_bench.phys_phases import _hull_calc
G=D/'range_protocol.json'
def check_range():
    check_design()
    if '--range' in sys.argv:
        assert not G.exists()
        write(G,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
             design='After observing nominal shift. Re-read endpoints with separate three-point calibration. Ho6Co(2+x)Al(1-x). Fixed Ho. Vary one position x from -0.20 to 0.55 inclusive by 0.01, distinguish estimated -0.10..+0.44 bracket from guard points. Also discretize the segment with 2,3,12,55 nodes as numerical checks only. Hold the remaining three new nominal coordinates fixed. No selection by observed agreement. No change to H15 admissions.',
             sha256={str(f):sha(f) for f in [P('round9/range_ho.py'),D/'registration.json',D/'positions.csv',D/'summary.csv',P('round9/phase/fig_gr1_lrg.jpg'),P('round9/phase/figure1.csv')]}))
        (D/'range_protocol.sha256').write_text(sha(G),encoding='ascii')
    assert sha(G)==(D/'range_protocol.sha256').read_text()
    for f,h in js(G)['sha256'].items():assert sha(f)==h,f
def main():
    check_range()
    # Distinct linear determination: map the two internal compound points and the
    # left-hand base point directly without the extrapolated right vertex.
    ref=np.array([[679,104,1],[453,877,1],[130,877,1]],float)
    v=np.array([[1/3,0,2/3],[0,.25,.75],[0,7/19,12/19]],float)
    coords=np.array([[401,597,1],[320,737,1]],float)@np.linalg.solve(ref,v)
    x_est=(9*(coords[:,1]-coords[:,0])-1)/2
    x_other=pd.read_csv('round9/phase/figure1.csv').x_projected.dropna().values
    print('endpoints Al Co Ho in at.%',coords*100,'x',x_est,'vs',x_other)
    assert max(abs(x_est-x_other))<.04
    save(pd.DataFrame(dict(Al=coords[:,0]*100,Co=coords[:,1]*100,Ho=coords[:,2]*100,x=x_est,x_first=x_other)),D/'ends.csv')
    mod=js(prev/'structural/models.json')['core'][S]
    tab=pd.read_csv(D/'positions.csv',float_precision='round_trip')
    other=tab.loc[tab.formula!='Ho6Co2Al',['Al','Co','Ho']].values
    assert len(other)==29
    d=pd.read_csv(R/'observations.csv',float_precision='round_trip').query("system==@S").reset_index(drop=True)
    X=d[['x1','x2','x3']].values;y=d.low.values
    i,j=np.where(y[:,None]<y)
    results=[]
    for a in [*[np.array([i/100]) for i in range(-20,56)],*[np.linspace(-.1,.44,n) for n in (2,3,12,55)]]:
        vec=np.c_[1-a,2+a,6*np.ones(len(a))]/9
        model=dict(mod,phases=np.vstack([other,vec]).tolist())
        _hull_calc(model)
        cs=[];res=[]
        for h in model['centres']['H']:
            o=redistribute(h,model['radii'],model['planes'],f=.15)
            z=np.array(o['at_frac'])
            res.append(max(abs(.85*z+.15*np.array(o['products'])-h)))
            assert o['status']=='ok' and res[-1]<1e-8 and o['residual']<1e-7
            cs.append(z)
        score=-50*abs(X[:,None,:]-cs).sum(2).min(1)
        c=win(score,i,j)/len(i)
        best=score[y==y.max()][0]
        rank=1+sum(score>best+1e-9);end=sum(score>=best-1e-9)
        sorted_vals=np.argsort(-score)
        results.append([len(a),min(a),max(a),min(a)>=-.1 and max(a)<=.44,c,top(score,2,y==y.max()),rank,end,max(res),*(100*cs[1]),d.formula[sorted_vals[0]],d.formula[sorted_vals[1]]])
    out=pd.DataFrame(results,columns='nodes start end inside C Hit2 rank_low rank_high max_error Al2 Co2 Ho2 rec1 rec2'.split())
    assert abs(out.loc[(out.nodes==1)&(out.start==0),'C'].iat[0]-pd.read_csv(D/'summary.csv').C.iat[15])<1e-10
    save(out,D/'range.csv')
    print(out.groupby(['inside','nodes'])[['C','Hit2','rank_low','rank_high']].agg(['min','max']))
if __name__=='__main__':main()
