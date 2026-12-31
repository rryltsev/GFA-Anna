"""Published Fe-Ge liquid functions and 17 C53 compositions. Standard library only."""
from pathlib import Path
from math import exp, log, sqrt, fsum
from statistics import fmean
from itertools import product
import csv, re

BASE=Path(__file__).resolve().parent
OUT=BASE/'results'
R=8.31446261815324

def load(rel):
    with (BASE/rel).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))

def save(name,items):
    with (OUT/name).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(items[0]),lineterminator='\n')
        w.writeheader()
        for r in items:w.writerow({k:format(v,'.13g') if isinstance(v,float)else v for k,v in r.items()})

coeff=load('input/parameters.csv')
assert [(r['x'],r['power'])for r in coeff]==[('Ge','0'),('Ge','1')]
B=[tuple(float(r[k])for k in ['H_J_mol','S_J_mol_K'])for r in coeff]
def value(x,t):
    """x = mole fraction of Ge. Outputs in J/mol, J/mol/K and Raoult activities."""
    assert 0<=x<=1
    def prop(a,b):
        p=a+(2*x-1)*b
        z=x*(1-x)*p
        dz=(1-2*x)*p+2*b*x*(1-x)
        return z,z-x*dz,z+(1-x)*dz
    g,f,e=prop(*(h-t*s for h,s in B))
    h,hf,hg=prop(*(h for h,s in B))
    s=prop(*(s for h,s in B))[0]
    assert abs(g-(1-x)*f-x*e)<1.e-8 and abs(h-g-t*s)<1.e-8
    return dict(x_Ge=x,Gex_J_mol=g,Gex_Fe_J_mol=f,Gex_Ge_J_mol=e,a_Fe=(1-x)*exp(f/(R*t)),
                a_Ge=x*exp(e/(R*t)),H_J_mol=h,Sex_J_mol_K=s,Hbar_Fe=hf,Hbar_Ge=hg)

def replay():
    test=[]
    for r in load('input/tables34.csv'):
        y=value(float(r['x_Ge']),1870)
        for k in list(r)[1:]:
            delta=y[k]-float(r[k])
            if k.startswith('a_'): assert abs(delta)<.00051
            elif k=='Sex_J_mol_K': assert abs(delta)<=.00501
            else: assert abs(delta)<1.51,(k,delta)
            y['diff_'+k]=delta
        test.append(y)
    assert len(test)==11
    save('replay1870.csv',test)

def metrics(group,method,err):
    return dict(group=group,method=method,n=len(err),MAE=fmean(map(abs,err)),bias=fmean(err),
                RMSE=sqrt(fmean(v*v for v in err)),max_abs=max(map(abs,err)))

def independent():
    activities=load('../liquid1988/activity.csv')
    heats=load('../liquid1988/enthalpy.csv')
    assert len(activities)==len(heats)==23
    out=[]
    for r,h in zip(activities[1:-1],heats[1:-1]):
        assert h['x_Ge']==r['x_Ge']
        x=float(r['x_Ge']); t=float(r['T_K'])
        y=value(x,t)
        row=dict(x_Ge=x,T_activity_K=t,T_H_min=float(h['T_min_K']),T_H_max=float(h['T_max_K']),
                 a_status=r['status'],H_status=h['status'])
        for k,l in [('a_Fe','a_Fe'),('a_Ge','a_Ge'),('H_J_mol','Hmix_kJ_mol')]:
            v=y[k] if k.startswith('a_') else y[k]/1000
            num=float((r if k.startswith('a_') else h)[l])
            row.update({l+'_1988':num,l+'_1978':v,'diff_'+l:v-num})
        out.append(row)
    save('versus1988.csv',out)
    stat=[]
    for label in ('a_Fe','a_Ge','Hmix_kJ_mol'):
        for group in ('all','without_flagged'):
            e=[q['diff_'+label]for q in out if group=='all' or
               not q['a_status' if label.startswith('a_') else 'H_status'].startswith('check_')]
            stat.append(metrics(group,label,e))
    save('scores1988.csv',stat)
    # Alternative enthalpy only. Linear interpolation of the normalized binary H at qGe.
    points=[(float(r['x_Ge']),float(r['Hmix_kJ_mol']))for r in heats[1:-1]]
    def alternative(x):
        for (u,h),(v,k)in zip(points,points[1:]):
            if u<=x<=v:
                return ((v-x)*h/(u*(1-u))+(x-u)*k/(v*(1-v)))/(v-u)
        raise ValueError(x)
    return alternative

def ternary(alt):
    archive={r['code']:r for r in load('input/comparison17.csv')}
    assert set(archive)=={str(n) for n in range(761,778)}
    original=BASE/'../../../ChapterComparison/results/archive427.csv'
    if original.is_file():
        complete={r['code']:r for r in load(original)}
        for code,row in archive.items():
            assert all(complete[code][k]==v for k,v in row.items()), code
    coeffs={}
    for r in load('../input/coefficients.csv'):
        q=coeffs.setdefault((r['pair'],r['origin']),{})
        v=(float(r['a_J_mol']),float(r['b_J_mol_K']))
        assert q.setdefault(int(r['order']),v)==v
    choices=list(product(*[sorted(o for pair,o in coeffs if pair==k)for k in ('AL-FE','AL-GE')]))
    assert len(choices)==18
    def calc(a,f,g,t,model):
        assert abs(a+f+g-1)<1e-10
        yf=(1+g-f)/2 # projected xGe
        def binary(el,z,origin):
            return [a*z*sum(v[j]*(a-z)**k for k,v in coeffs['AL-'+el,origin].items())/1000 for j in (0,1)]
        af,lg=binary('FE',f,model[0]),binary('GE',g,model[1])
        hfg,sfg=(f*g*(B[0][i]+B[1][i]*(g-f))/1000 for i in (0,1))
        h=af[0]+lg[0]+hfg
        def gex(T):return af[0]+lg[0]+T*(af[1]+lg[1])+hfg-T*sfg
        dt=.02
        check=h-(gex(t)-t*(gex(t+dt)-gex(t-dt))/(2*dt))
        assert abs(check)<1.e-7
        assert abs(value(yf,t)['H_J_mol']/1000*f*g/(yf*(1-yf))-hfg)<1.e-9
        return dict(H_AlFe=af[0],H_AlGe=lg[0],H_FeGe=hfg,C2_exp=h,Gex=gex(t),
                    Sex_J_mol_K=(h-gex(t))*1000/t,check_derivative=check,xGe_projected=yf)
    base=('18Zie','06Isl')
    old={r['id']:r for r in load('../results/diagnostic17.csv')}
    data=[]; variants={o:[]for o in choices}
    for r in load('../results/archive17.csv'):
        i=r['id'];t=float(r['T_K']);ref=float(r['H_C53'])
        v=archive[i]
        assert t==1740 and ref==float(v['reference'])
        counts=dict(re.findall(r'([A-Z][a-z])=(\d+)',v['counts']))
        form=dict(re.findall(r'([A-Z][a-z])([.\d]+)',v['form']))
        a,f,g=[float(r['x_'+k])for k in ('Al','Fe','Ge')]
        for k,x in zip(('Al','Fe','Ge'),(a,f,g)):
            assert abs(int(counts[k])/800-x)<1.e-10 and abs(float(form[k])-x)<1.e-10
        main=calc(a,f,g,t,base)
        assert abs(main['H_AlFe']-float(old[i]['H_AlFe']))<1e-8
        assert abs(main['H_AlGe']-float(old[i]['H_AlGe']))<1e-8
        vals=[]
        for other in choices:
            y=calc(a,f,g,t,other)['C2_exp']
            vals.append(y);variants[other].append(y-ref)
        h=main['C2_exp']
        row=dict(id=i,T_K=int(t),x_Al=a,x_Fe=f,x_Ge=g,section=r['Ge_fraction_in_FeGe'],H_exp=ref,
                 reported_pm=float(r['reported_pm']),**main,C2_nominal=h,C2_cell=h,error=h-ref,
                 min_C2=min(vals),max_C2=max(vals),H_2003_only=float(old[i]['H_hybrid']),
                 H_1988_only=main['H_AlFe']+main['H_AlGe']+f*g*alt(main['xGe_projected']),
                 M_V2=float(v['M']),D_V2_RK=float(v['RK']),GRACE_archive_unverified=float(v['GRACE_cell']),
                 phase='LIQUID_reported',equilibrium='not_checked')
        data.append(row)
    assert [int(r['id']) for r in data]==list(range(761,778))
    stat=[]
    for group in ['all']+list(dict.fromkeys(r['section']for r in data)):
        sub=[r for r in data if group=='all' or r['section']==group]
        for k in ('C2_exp','H_1988_only','H_2003_only','M_V2','D_V2_RK'):
            score=metrics(group,k,[s[k]-s['H_exp']for s in sub])
            stat.append(score)
            if group=='all':print(k,round(score['MAE'],6),round(score['bias'],6))
    save('calc.csv',data)
    save('scores.csv',stat)
    save('variants.csv',[dict(Al_Fe=v[0],Al_Ge=v[1],primary=int(v==base),**metrics('all','C2_exp',err))
                         for v,err in variants.items()])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    OUT.mkdir(exist_ok=True)
    replay()
    ternary(independent())
