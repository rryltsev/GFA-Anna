"""Continuous structural perturbations of Al-Co-Ho. All coordinates in Al, Co, Ho order."""
from round8.strict import P,prev,R,js,sha,write,lock,save,parse,top
from round9.w03.yb import direct
from gfa_bench.phys_phases import _hull_calc,redistribute
from datetime import datetime,timezone
import sys,numpy as np,pandas as pd
D=P('round9/w05');A=D/'phase';W=P('round9/ho');S='Al-Co-Ho';f=.15
def register():
    lock()
    path=D/'ho_replay.json';checksum=D/'ho_replay.sha256'
    if '--register' in sys.argv:
        assert not path.exists() and not checksum.exists()
        paths=[D/'ho_replay.py',D/'ho.py',D/'ho_protocol.json',D/'adapter.json',D/'verify_ho.py',P('round9/w03/yb.py'),A/'amendments.csv',A/'Ho3Co4Al12_archive.cif',A/'replacements.csv',
               A/'CoHo22_p3.png',A/'CoHo22_p5.png',W/'positions.csv',W/'registration.json',W/'range_protocol.json',
               W/'centres.csv',W/'summary.csv',W/'range.csv',R/'observations.csv',prev/'structural/models.json',
               P('gfa_bench/phys_phases.py')]
        write(path,dict(utc=datetime.now(timezone.utc).isoformat(),deviation='Restore elements argument for hull; compare archived approximate W01 coordinates at 1e-7 instead of 1e-8 (x=0.18: 2.73184e-8). No change to novel KKT tests, pair ordering, metrics or scope.',purpose='No fitting. Check all 16 registered Al-Co-Ho subsets and all 55 single Ho6 x values plus a continuous x interval [-0.10,0.44]. Compare old to the new Ho3Co4.11Al11.89 point. Test invariance over t in [0,1] for Co on 2b, and omission vs replacement by the whole binary interval Co fraction [0.836,0.855]. Structural only, not a full isotherm. Evaluate first-order conditions with normalized radii, f=0.15. Check two centres and all 108 pairs, C and Hit2.',sha256={p.as_posix():sha(p)for p in paths}))
        checksum.write_text(sha(path),encoding='ascii')
    assert sha(path)==checksum.read_text()
    for p,v in js(path)['sha256'].items():assert sha(p)==v,p
def co(t):return np.array([12-t,4+t,3])/19
def bi(t):return np.array([0,t,1-t])
def ho6(t):return np.array([1-t,2+t,6])/9
def near(z,q,curve,lo,hi):
    u=curve(0);d=curve(1)-u
    t=np.clip(((z-u)*q)@d/((d*q)@d),lo,hi)
    return t,((curve(t)-z)**2)@q
def optimize(h,pts,r):
    keys=list(pts);a=np.array(list(pts.values()));q=r/r.mean()
    assert np.max(abs(a.sum(1)-1))<1e-10 and a.min()>=0
    m=dict(elements=S.split('-'),phase_names=keys,phases=a.tolist(),radii=r.tolist())
    _hull_calc(m)
    o=redistribute(h,m['radii'],m['planes'],f=f)
    assert o['status']=='ok'
    b=np.array(o['at_frac']);order=np.argsort((a-b)**2@q)
    z,p,idx,w=direct(h,a[order],r)
    assert abs(w.sum()-1)<1e-10 and min(w)>=-1e-10 and min(z)>0
    assert np.max(abs((1-f)*z+f*p-h))<1e-11
    dist=(a-z)**2@q;err=np.max(abs(z-b))
    assert err<1e-7 and np.max(dist[order[idx]])-min(dist)<1e-10
    return z,min(dist),','.join(keys[j]for j in order[idx]),','.join('%.12g'%v for v in w),err
def run(record=False):
    register()
    reg=pd.read_csv(W/'positions.csv',float_precision='round_trip').set_index('formula')
    ref=pd.read_csv(W/'centres.csv',float_precision='round_trip')
    prev_scores=pd.read_csv(W/'summary.csv');rg=pd.read_csv(W/'range.csv')
    m=js(prev/'structural/models.json')['core'][S];r=np.array(m['radii']);q=r/r.mean()
    assert len(reg)==30 and m['elements']==list(reg.columns)==S.split('-')
    new=pd.read_csv(A/'amendments.csv').formula.item()
    assert new=='Ho3Co4.11Al11.89'
    np.testing.assert_allclose([parse(new)[k]/19 for k in reg.columns],co(.11),rtol=0,atol=1e-11)
    d=pd.read_csv(R/'observations.csv',float_precision='round_trip').query('system==@S')
    y=d.low.values;X=d[['x1','x2','x3']].values;i,j=np.where(y[:,None]<y)
    assert len(y)==17 and len(i)==108
    rows=[];rank=[];points=[]
    def evaluate(case,pts,cont=False):
        old=[];added=[];bare=[]
        for no,h in enumerate(np.array(m['centres']['H']),1):
            z0,_,_,_,_=optimize(h,pts,r)
            z1,_,_,_,_=optimize(h,{**pts,new:co(.11)},r)
            independent={k:v for k,v in pts.items()if k!='Co5.5Ho'}
            z,minimum,support,w,err=optimize(h,independent,r)
            t,g=near(z,q,co,0.,1.);u,b=near(z,q,bi,.836,.855)
            active,margin=near(z,q,ho6,-.1,.44) if cont else (None,None)
            # The reduced problem gives an exact solution for every superset
            # if the smallest omitted directional derivatives are nonnegative.
            assert g-minimum>1e-9 and b-minimum>1e-9
            if cont:assert margin-minimum>=-1e-11
            delta=max(abs(z-z0).max(),abs(z-z1).max())
            assert delta<1e-9
            rows.append([case,no,*z,support,w,minimum,t,g-minimum,u,b-minimum,active,None if margin is None else margin-minimum,delta,err])
            old.append(z0);added.append(z1);bare.append(z)
        def score(a):
            s=-50*abs(X[:,None,:]-np.array(a)).sum(axis=2).min(1);w=s[j]-s[i]
            return s,np.where(w>1e-9,1.,np.where(w< -1e-9,0.,.5))
        s0,v0=score(old);s1,v1=score(added);s,v=score(bare)
        assert np.array_equal(v0,v1)and np.array_equal(v0,v)
        assert max(abs(s-s0).max(),abs(s-s1).max())<1e-8
        hit=top(s,2,y==y.max());rank.append([case,len(y),len(v),v.sum(),v.mean(),hit,np.sum(v!=v0),np.sum(v!=v1)])
        for a,b in zip(d.obs_id,s):points.append([case,a,b])
        return np.array(bare),v.mean(),hit
    full={k:t.to_numpy()for k,t in reg.iterrows()}
    assert list(full)[-4:]==['Ho10CoAl3','Ho14Co3Al3','Ho6Co2Al','Ho3Co3Al']
    for mask in range(16):
        sub={k:v for i,(k,v)in enumerate(full.items())if i<26 or mask&(1<<(i-26))}
        z,c,h=evaluate('mask%02d'%mask,sub)
        np.testing.assert_allclose(z,ref[ref['mask']==mask][['x1','x2','x3']],rtol=0,atol=1e-8)
        assert abs(prev_scores.C.iat[mask]-c)<1e-10 and h==prev_scores.Hit2.iat[mask]
    for x in [k/100 for k in range(-10,45)]+[None]:
        sub=full.copy();sub.pop('Ho6Co2Al')
        if x is None:
            sub.update({'Ho6_lo':ho6(-.1),'Ho6_hi':ho6(.44)});cmp=rg[rg.nodes>1]
        else:
            sub['Ho6_single']=ho6(x);cmp=rg[(rg.nodes==1)&(rg.start==x)]
        z,c,h=evaluate('continuum'if x is None else 'x%+.2f'%x,sub,x is None)
        assert len(cmp)==(4 if x is None else 1) and (abs(cmp.C-c)<1e-10).all()and(cmp.Hit2==h).all()
        assert abs(cmp[['Al2','Co2','Ho2']].values/100-z[1]).max()<1e-7
    assert len(rows)==144 and len(rank)==72 and len(points)==1224
    for name,data,cols in [('certificate',rows,'case centre Al Co Ho support weights minimum t_Co4 gap_ternary Co_fraction gap_binary x_Ho6 gap_Ho6 max_delta solver_error'),('scores',rank,'case n pairs correct C Hit2 changed_binary changed_ternary'),('predictions',points,'case obs_id H15')]:
        df=pd.DataFrame(data,columns=cols.split());p=D/('ho_'+name+'.csv')
        if record:save(df,p)
        pd.testing.assert_frame_equal(df,pd.read_csv(p,float_precision='round_trip'),check_dtype=False,atol=1e-11,rtol=0)
        if name=='certificate':print(df[['gap_ternary','gap_binary','max_delta','solver_error']].agg(['min','max']));print(df.tail(2).to_string(index=False))
    print('Al-Co-Ho OK',rank[15],rank[-1])
if __name__=='__main__':run('--register'in sys.argv)
