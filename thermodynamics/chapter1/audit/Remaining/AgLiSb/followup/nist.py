"""Numerical check against the archived binary data, without re-estimation."""
from calculate import R, ag_li, read, save
from math import log, exp, sqrt
from statistics import fmean

def run():
    data=[]
    for r in read('../input/AgLi.csv'):
        x,t,y,u=(float(r[k]) for k in ('xLi','T','value','U95'))
        g,h,_=ag_li(1-x,t)
        mu_obs=mu_calc=''
        if r['quantity']=='H_kJ_mol':
            v=h/1000
        else:
            assert r['quantity']=='aLi'
            def partial(dx):
                sl=(ag_li(1-x-dx,t)[0]-ag_li(1-x+dx,t)[0])/(2*dx)
                return g+(1-x)*sl
            mu=partial(1.e-5)
            assert abs(mu-partial(5.e-6))<.001
            mu_obs=R*t*log(y/x)/1000
            mu_calc=mu/1000
            v=x*exp(mu/(R*t))
        data.append(dict(**r,Wang2014=v,error=v-y,within_U95=int(abs(v-y)<=u),
                         mu_ex_obs_kJ_mol=mu_obs,mu_ex_calc_kJ_mol=mu_calc))
    for label,n in [('H_kJ_mol',37),('aLi',67)]:
        subset=[a for a in data if a['quantity']==label]
        assert len(subset)==n
        e=[a['error'] for a in subset]
        print(label,n,'MAE',fmean(map(abs,e)),'RMSE',sqrt(fmean(v*v for v in e)),
              'bias',fmean(e),'within',sum(a['within_U95'] for a in subset))
    save('binary104',[{k:format(v,'.10g')if isinstance(v,float)else v for k,v in r.items()} for r in data])

if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    run()
