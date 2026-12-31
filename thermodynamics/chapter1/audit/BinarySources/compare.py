"""Offline comparison on digitized ordinates. Thermochemical input is the chapter itself."""
import csv
import numpy as np
from pathlib import Path
from collections import defaultdict

ROOT=Path(__file__).resolve().parent

def read(f):
    with (ROOT/f).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))

def save(name,rows):
    with (ROOT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})

elements={r['element']:r for r in read('../Miedema/sources/chapter_params.csv')}
archive=read('../Miedema/input/archive584.csv')
alpha={'Cu':.07,'In':.07,'Zr':.04,'Ni':.04,'Al':.07,'Sc':.07,'Ti':.04}

def parameters(name):
    A,B=name.split('-')
    a,b=elements[A],elements[B]
    S,T=[float(r['V_cm3'])**(2/3) for r in (a,b)]
    n,m=[float(r['n_WS'])**(1/3) for r in (a,b)]
    dp=float(a['phi_V'])-float(b['phi_V'])
    tt=a['block_chart']==b['block_chart']=='T'
    R=0. if tt else float(a['R_i_chart'])*float(b['R_i_chart'])
    P=14.1 if tt else 12.35
    return S,T,n,m,dp,R,P

def prediction(name,x,mode='chart'):
    A,B=name.split('-')
    S,T,n,m,dp,R,P=parameters(name)
    if P==14.1 and mode in ('P14.2','Kohler_edge'):P=14.2
    if mode=='R0.73':R*=.73
    g=P*(-dp*dp+9.4*(n-m)**2-R)/(.5/n+.5/m)
    if mode in ('volume','Kohler_edge'):
        v=x*T/((1-x)*S+x*T)
        f,h=(v,1-v) if mode=='volume' else (1.,1.)
        S,T=S*(1+alpha[A]*dp*f),T*(1-alpha[B]*dp*h)
    y=x*(1-x)*g
    return y*(x*S+(1-x)*T) if mode=='Kohler_edge' else y/(x/S+(1-x)/T)

def p_interval(name,x,y,dx,dh):
    # Independent rectangular tolerances around each traced column. The
    # composition factor is unimodal, so these are its exact interval extrema.
    S,T,*_,p=parameters(name)
    peak=S**.5/(S**.5+T**.5)
    at=np.vstack([x-dx,x+dx,np.clip(peak,x-dx,x+dx)])
    u=-prediction(name,at)/p
    assert np.min(u)>0
    return np.max((-y-dh)/np.max(u,axis=0)),np.min((-y+dh)/np.min(u,axis=0))

def main():
    grids=read('grid.csv')
    groups=defaultdict(list)
    for r in read('curves.csv'):
        groups[r['system']].append(r)
    curves=[]; rows=[]; checks=[]; alternatives=[]
    assert len(groups)==len(grids)==5
    for (name,points),grid in zip(groups.items(),grids):
        A,B=name.split('-')
        x,y,y_alt=np.array([[float(r[k]) for k in ['xB','H_graph','H_linear_weight']] for r in points]).T
        assert len(x)==754 and np.all(np.diff(x)>0)
        dx,dh=float(grid['x_per_pixel']),float(grid['H_per_pixel'])
        # Equal weight on a fixed 1%-step grid in the untruncated interior.
        u=np.arange(2,99)/100
        trace=np.interp(u,x,y)
        M=prediction(name,u)
        P=parameters(name)[-1]
        fit=P*(M@trace)/(M@M)
        p1,p2=p_interval(name,x,y,dx,dh)
        p3,p4=p_interval(name,x,y,2*dx,2*dh)
        for mode in ('chart','P14.2','volume','R0.73','Kohler_edge'):
            h=prediction(name,u,mode)
            err=h-trace
            alternatives.append(dict(system=name,mode=mode,n=len(u),MAE=np.mean(abs(err)),
                  RMSE=np.sqrt(np.mean(err**2)),max_abs=max(abs(err)),MAE_px=np.mean(abs(err))/dh))
        curves.append(dict(system=name,figure=points[0]['figure'],n=len(u),P_test=P,P_scale_fit=fit,
             P_low_px1=p1,P_high_px1=p2,P_low_px2=p3,P_high_px2=p4,
             MAE_kJmol=np.mean(abs(M-trace)),MAE_pixels=np.mean(abs(M-trace))/dh,
             centroid_MAE=np.mean(abs(y-y_alt)),H50=prediction(name,.5)))
        current=[]
        for r in archive:
            if r['sys']!=name:continue
            t=float(r['form'].split(B)[1])
            a=float(r['m'])
            g=np.interp(t,x,y)
            inv=np.interp(1-t,x,y)
            # Allow independent ±2 px uncertainty and last-place composition rounding.
            delta=.5*10**(-len(r['form'].split(B)[1].split('.')[1]))
            delta_h=.5*10**(-len(r['m'].split('.')[1]))
            low,high=t-2*dx-delta,t+2*dx+delta
            assert x.min()<low<high<x.max()
            vv=np.interp(np.r_[low,x[(x>=low)&(x<=high)],high],x,y)
            Hlo,Hhi=min(vv)-2*dh,max(vv)+2*dh
            rec=dict(system=name,idx=r['idx'],ref=r['ref'],T_K=r['temp'],xB=t,M_archive=a,H_plot=g,
                     plot_low=Hlo,plot_high=Hhi,archive_minus_plot=a-g,abs_error=abs(a-g),
                     outside=int(a+delta_h<Hlo or a-delta_h>Hhi),plot_reversed=inv,
                     chart_formula=prediction(name,t),Kohler_edge=prediction(name,t,'Kohler_edge'))
            rows.append(rec);current.append(rec)
        errs=[r['abs_error'] for r in current]
        checks.append(dict(system=name,figure=points[0]['figure'],n=len(current),MAE_graph=np.mean(errs),
             MAE_reversed=np.mean([abs(r['plot_reversed']-r['M_archive']) for r in current]),
             outside_2px=sum(r['outside'] for r in current),max_abs=max(errs),
             worst_idx=current[np.argmax(errs)]['idx']))
    assert len(rows)==46
    assert len(read('chart_centers.csv'))==12
    assert sum(r['outside'] for r in rows)==44
    assert {r['idx'] for r in rows if not r['outside']}=={'426','427'}
    assert all(r['MAE_pixels']<1 for r in curves)
    for r in curves:
        assert r['P_low_px1']<=r['P_test']<=r['P_high_px1']
        if r['P_test']==14.1:
            assert r['P_high_px2'] < 14.2
    save('formula_check.csv',curves)
    save('alternatives.csv',alternatives)
    save('archive_points.csv',rows)
    save('archive_check.csv',checks)
    print('Verified 5 curves, 12 graph centers and',len(rows),'archive records.')
if __name__=='__main__':main()
