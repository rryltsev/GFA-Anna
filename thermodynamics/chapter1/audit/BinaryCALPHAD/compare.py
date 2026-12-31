"""Offline homogeneous liquid H_mix, consistency and stability tests at Appendix A coordinates."""
from math import log, sqrt
from statistics import fmean
from collections import defaultdict,Counter
from extract import read,save

def liquid(x,T,coefs):
    # x is the fraction of element B. k is the actual power (not the row number).
    z=1-2*x
    def L(t,c):
        a,b,d,e,f=c
        return a+b*t+d*t*log(t)+e*t*t+f/t
    def G(t):
        return x*(1-x)*sum(z**k*L(t,c) for k,c in coefs.items())
    H=x*(1-x)*sum(z**k*(a-c*T-d*T*T+2*e/T) for k,(a,b,c,d,e) in coefs.items())
    h=.01
    check=G(T)-T*(G(T+h)-G(T-h))/(2*h)
    # Curvature of Gmix with ideal solution term, in J/mol at fixed T,P.
    poly=sum(z**k*L(T,c) for k,c in coefs.items())
    first=sum(-2*k*z**(k-1)*L(T,c) for k,c in coefs.items() if k)
    second=sum(4*k*(k-1)*z**(k-2)*L(T,c) for k,c in coefs.items() if k>=2)
    curv=8.314462618*T/(x*(1-x))-2*poly+2*z*first+x*(1-x)*second
    def total(y):
        return 8.314462618*T*(y*log(y)+(1-y)*log(1-y))+y*(1-y)*sum((1-2*y)**k*L(T,c) for k,c in coefs.items())
    dx=.0001
    approx=(-total(x+2*dx)+16*total(x+dx)-30*total(x)+16*total(x-dx)-total(x-2*dx))/(12*dx**2)
    assert abs(curv-approx)<.1
    assert abs(H-check)<.001
    # Search for a strictly lower liquid branch than the tangent at x.
    # A negative distance is a certificate of instability against separation.
    # A non-negative grid minimum is not a proof of global stability.
    slope=8.314462618*T*log(x/(1-x))+z*poly+x*(1-x)*first
    assert abs(slope-(total(x+1e-6)-total(x-1e-6))/2e-6)<.01
    g0=total(x)
    witness=min([(0.,x),(-g0+x*slope,0.),(-g0-(1-x)*slope,1.)]+
                [(total(y)-g0-(y-x)*slope,y) for y in (i/4000 for i in range(1,4000))])
    return H/1000,abs(H-check)/1000,curv/1000,witness[0]/1000,witness[1]

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    sets=defaultdict(dict)
    sources=defaultdict(list)
    models={}
    old='../BinaryComparison/input/'
    for r in read(old+'coefficients.csv')+read('coefficients.csv'):
        name=r['model']
        pair=r.get('system',r.get('pair'))
        series=sets[pair,name]
        k=int(r['k'])
        assert k not in series
        series[k]=tuple(float(r[i]) for i in 'abcde')
        if name not in sources[pair]:sources[pair].append(name)
        if r.get('role')=='main':models[pair]=name
    for r in read('sources.csv'):
        if r['selection']=='primary':
            assert r['pair'] not in models
            models[r['pair']]=r['model']
    assert len(models)==len(sources)==44
    states=[];alternatives=[];mismatch=0
    for r in read('../BinaryComparison/results/archive157.csv'):
        pair=r['pair']
        T,x,ref=map(float,[r['T'],r['xB'],r['reference']])
        row={k:r[k] for k in ('id','pair','xB','T','T_file','reference','V2','GRACE','RK','kind','revised_use','old_ref')}
        row.update(T_match=int(abs(float(r['T_file'])-T)<=.20000001),origin='legacy' if r['CALPHAD'] else 'SGTE' if pair in models else 'missing')
        values=[]
        for name in sources.get(pair,[]):
            H,d,curv,td,y=liquid(x,T,sets[pair,name])
            rev,_,_,tdr,_=liquid(1-x,T,{k:tuple((-1)**k*a for a in c) for k,c in sets[pair,name].items()})
            assert abs(H-rev)<1e-9 and abs(tdr-td)<1e-9
            primary=name==models[pair]
            values.append(H)
            v=dict(model=name,H_CALPHAD=H,delta=H-ref,derivative_diff=d,Gxx=curv,spinodal=int(curv<0),
                   min_tangent_distance=td,witness_xB=y if td< -1.e-6 else '',liquid_split=int(td< -1.e-6))
            alternatives.append(dict(id=r['id'],pair=pair,T=T,xB=x,primary=int(primary),**v))
            if primary:
                row.update(v)
                if r['CALPHAD']:
                    mismatch=max(mismatch,abs(H-float(r['CALPHAD'])))
                    assert mismatch<1e-7,(row,mismatch)
        if not values:
            assert r['id']=='419' and pair=='Na-Tl'
            row.update(dict.fromkeys(['model','H_CALPHAD','delta','derivative_diff','Gxx','spinodal','min_tangent_distance','witness_xB','liquid_split'],''))
        row.update(n_sets=len(values),range_kJmol=max(values)-min(values) if len(values)>1 else '')
        states.append(row)
    assert len(states)==157 and Counter(s['origin'] for s in states)==dict(legacy=118,SGTE=38,missing=1)
    def export(name,data):
        save(name,[{k:format(v,'.12g') if isinstance(v,float) else v for k,v in row.items()} for row in data])
    export('comparison157.csv',states)
    export('sensitivity.csv',alternatives)
    stats=[]
    for label,rows in [('three_T',[s for s in states if s['T_match']]),
                       ('four_T',[s for s in states if s['T_match'] and s['model']]),
                       ('four_T_no_LL_flag',[s for s in states if s['T_match'] and s['model'] and not s['liquid_split']]),
                       ('four_T_new',[s for s in states if s['T_match'] and s['origin']=='SGTE']),
                       ('four_T_legacy',[s for s in states if s['T_match'] and s['origin']=='legacy'])]:
        for key in ['V2','GRACE','RK']+([] if label=='three_T' else ['H_CALPHAD']):
            by_pair=defaultdict(list);errors=[]
            for s in rows:
                err=float(s[key])-float(s['reference'])
                errors.append(err)
                by_pair[s['pair']].append(abs(err))
            stats.append(dict(subset=label,method=key,n=len(rows),systems=len(by_pair),
                              MAE=fmean(map(abs,errors)),macro_MAE=fmean(fmean(g) for g in by_pair.values()),
                              bias=fmean(errors),RMSE=sqrt(fmean(t*t for t in errors))))
    export('scores.csv',stats)
    print('liquid split flags:',[(s['id'],s['model'],round(s['min_tangent_distance'],5)) for s in alternatives if s['liquid_split']])
    print('rows, H checks, max FD difference, max legacy difference:',len(states),len(alternatives),
          max(r['derivative_diff'] for r in alternatives),mismatch)
    print('spinodal candidates:',[(s['id'],s['pair'],round(s['Gxx'],2)) for s in states if s['spinodal']])
    print('ranges:',[(s['id'],s['pair'],round(s['range_kJmol'],2)) for s in states if s['range_kJmol'] and s['range_kJmol']>2])
if __name__=='__main__':main()
