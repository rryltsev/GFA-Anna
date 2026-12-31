"""Recompute Au-Ga-In Hmix on the published, archived and MD grids (kJ/mol atoms).
Python 3.11+, no packages required. See verify_phases.py for the TDB cross-check.
"""
from pathlib import Path
import csv
from collections import defaultdict, Counter
from itertools import combinations
import math
from statistics import fmean
import sys

ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent/'ChapterComparison'
sys.path.insert(0,str(BASE))
from liquid import miedema
OUT=ROOT/'results'
EL=('Au','Ga','In')
TEMPS=(1223,1323,1423)
if not __debug__: raise RuntimeError('Assertions must be enabled')

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,records):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
        w.writeheader()
        for r in records:w.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in r.items()})

rk={r['System']:[float(r[f'a{i}'])/1000 for i in range(4)] for r in read(BASE/'input/rk.csv')}
# Independent transcription of the LIQUID interactions in Ghasemi 2014, p. 32.
# Pair keys are indices in EL. L = a + b*T + c*T*ln(T) in J/mol atoms.
L={(0,1):[(-71830.123,42.286,-4.289),(-22892.323,5.069,0),(-8839.911,7.674,0)],
   (0,2):[(-76196.19,64.2914,-6.6375),(-31134.02,81.3582,-8.5134)],
   (1,2):[(4450,1.19185,0),(0,.259,0)]}

def rk_sum(x,coeff):
    return sum(x[i]*x[j]*sum((x[i]-x[j])**k*v for k,v in enumerate(vals))
               for (i,j),vals in coeff.items())

def parts(x,T):
    a,g,i=x
    assert abs(sum(x)-1)<1e-10 and min(x)>=0 and 298.15<T<3000
    # H = G - T dG/dT. The ideal term and the pure liquid references cancel.
    h2=rk_sum(x,{ij:[A-C*T for A,B,C in p] for ij,p in L.items()})/1000
    h3=20.500*a*g*i     # single symmetric ternary parameter
    cp=rk_sum(x,{ij:[-C for A,B,C in p] for ij,p in L.items()})
    def gmix(t):
        ideal=8.3145*t*sum(y*math.log(y) for y in x if y>0)
        return (ideal+rk_sum(x,{ij:[A+B*t+C*t*math.log(t) for A,B,C in p] for ij,p in L.items()}))/1000+h3
    dt=.02
    diff=gmix(T)-T*(gmix(T+dt)-gmix(T-dt))/(2*dt)-h2-h3
    assert abs(diff)<1e-7
    return h2,h3,cp,diff

def predict(x,T):
    h2,d3,cp,diff=parts(x,T)
    D=rk_sum(x,{(i,j):rk[EL[i]+'-'+EL[j]] for i,j in combinations(range(3),2)})
    p=dict(M_V2=miedema(dict(zip(EL,x))),D_V2_RK=D,C2=h2,C3=h2+d3,
           ternary_increment=d3,Cp_ex_J_mol_K=cp,derivative_error=diff)
    assert all(math.isfinite(v) for v in p.values())
    return p
METHODS=('M_V2','D_V2_RK','C2','C3')

def stats(group,points,methods=METHODS,ref='H_exp',weight='row'):
    results=[]
    for m in methods:
        deviations=defaultdict(list)
        for i,r in enumerate(points):
            k=(r['T_K'],r['x_Au'],r['x_Ga'],r['x_In']) if weight=='state' else i
            deviations[k].append(r[m]-r[ref])
        e=list(map(fmean,deviations.values()))
        results.append(dict(selection=group,weight=weight,n=len(e),method=m,MAE=fmean(map(abs,e)),
                            bias=fmean(e),RMSE=math.sqrt(fmean(y*y for y in e)),max_abs=max(map(abs,e))))
    return results

def load_points():
    paired=read(ROOT/'input/measurements.csv')
    assert [int(r['id']) for r in paired]==list(range(840,860))
    for j,r in enumerate(paired):r.update(series='II',step=str(j))
    additional=read(ROOT/'input/extra.csv')
    return paired,sorted(paired+additional,key=lambda r:(int(r['T_K']),r['series'],int(r['step'])))

def main():
    paired,source=load_points()
    originals=read(BASE/'results/archive427.csv')
    archived={r['code']:r for r in originals if r['system']=='Au-Ga-In'}
    calc=[];old=[];scores=[];controls={}; prev={}
    for r in source:
        T=int(r['T_K']);s=r['series'];step=int(r['step']);key=r['id']
        x=tuple(float(r['x_'+k]) for k in EL)
        h=float(r['H_kJ_mol'])
        assert T in TEMPS and s in ('I','II') and r['source']=='C54'
        assert x[0]==x[1] and (x[2]>0)==bool(int(r['use_ternary']))==(step>0)
        assert prev.get((T,s),(-1,-1))[0]+1==step and prev.get((T,s),(-1,-1))[1]<x[2]
        prev[T,s]=(step,x[2])
        if step==0:assert controls.setdefault(T,h)==h
        pred=predict(x,T)
        row=dict(id=key,T_K=T,series=s,step=step,kind='ternary' if step else 'binary_reference',
                 x_Au=x[0],x_Ga=x[1],x_In=x[2],H_exp=h,u_exp=float(r['plusminus_kJ_mol']),**pred)
        for m in METHODS:row['err_'+m]=pred[m]-h
        # Subtract the inherited binary-reference error as a separate diagnostic.
        binary_err=parts((.5,.5,0),T)[0]-controls[T]
        row.update(C3_anchored=pred['C3']-(1-x[2])*binary_err,
                   C2_anchored=pred['C2']-(1-x[2])*binary_err)
        calc.append(row)
        if key not in archived:continue
        a=archived[key]
        assert r['form_A']==a['form'] and int(a['T'])==int(a['T_md'])==T
        assert float(r['H_archive_kJ_mol'])==float(a['reference'])
        orig=[float(r['x_'+k+'_archive']) for k in EL]
        assert abs(sum(orig)-1)<.00011
        xn=tuple(v/sum(orig) for v in orig)
        ns={i.split('=')[0]:int(i.split('=')[1]) for i in a['counts'].split()}
        cell=tuple(ns[i]/800 for i in EL)
        assert sum(ns.values())==800
        pn,pc=predict(xn,T),predict(cell,T)
        assert abs(pc['M_V2']-float(a['M']))<1e-7 and abs(pc['D_V2_RK']-float(a['RK']))<1e-7
        assert abs(float(a['GRACE_cell'])-float(a['GRACE']))<.0051
        old.append(dict(id=key,T_K=T,form=r['form_A'],sum_archive=sum(orig),
                        x_Au=xn[0],x_Ga=xn[1],x_In=xn[2],H_archive=float(a['reference']),
                        C2_nominal=pn['C2'],C3_nominal=pn['C3'],N_Au=ns['Au'],N_Ga=ns['Ga'],N_In=ns['In'],
                        **pc,GRACE_archive=float(a['GRACE_cell']),H_published=h,C3_published=pred['C3'],
                        dx_cell_atpct=100*max(abs(u-v) for u,v in zip(x,cell)),
                        dC3_cell_minus_published=pc['C3']-pred['C3'],
                        dC3_nominal_minus_published=pn['C3']-pred['C3'],
                        phase_MD='unverified',exact_experiment_cell=int(x==cell)))
    tri=[r for r in calc if r['step']]
    assert len(calc)==120 and len(old)==20 and len(tri)==114
    assert len({(r['T_K'],r['x_In']) for r in tri})==113
    assert len({r['id'] for r in calc})==120
    assert all(abs(parts((1/3,)*3,T)[1]-20.5/27)<1e-12 for T in TEMPS)
    for T in TEMPS:
        for i in range(3):
            v=[0.]*3;v[i]=1.
            assert abs(parts(v,T)[0])<1e-12 and abs(parts(v,T)[1])<1e-12
    for lab,group in [('table3',tri)]+[(str(t),[r for r in tri if r['T_K']==t]) for t in TEMPS]+[
        (f'{t}_{s}',[r for r in tri if r['T_K']==t and r['series']==s]) for t in TEMPS for s in ['I','II']]:
        scores+=stats(lab,group,METHODS+('C2_anchored','C3_anchored'))
    scores+=stats('table3',tri,weight='state')
    scores+=stats('binary_control_once_per_T',[r for r in calc if not r['step'] and r['series']=='I'])
    scores+=stats('archive_cell20_diagnostic',old,METHODS+('GRACE_archive',),ref='H_archive')
    cross=[]
    prev={}
    for r in read(ROOT/'input/cross_section.csv'):
        T=int(r['T_K']);s=r['series'];step=int(r['step'])
        x=tuple(float(r['x_'+e]) for e in EL)
        h=float(r['H_kJ_mol'])
        assert T in TEMPS and r['source']=='C54' and x[1]==x[2]
        assert (x[0]>0)==bool(int(r['use_ternary']))==(step>0)
        assert prev.get((T,s),(-1,-1))[0]+1==step and prev.get((T,s),(-1,-1))[1]<x[0]
        prev[T,s]=step,x[0]
        if not step:assert h==1.143
        p=predict(x,T)
        row=dict(id=r['id'],T_K=T,series=s,step=step,kind='ternary' if step else 'binary_reference',
                 x_Au=x[0],x_Ga=x[1],x_In=x[2],H_exp=h,u_exp=float(r['plusminus_kJ_mol']),**p)
        for m in METHODS:row['err_'+m]=p[m]-h
        for m in ('C2','C3'):row[m+'_anchored']=p[m]-(1-x[0])*(parts((0,.5,.5),T)[0]-1.143)
        cross.append(row)
    ct=[r for r in cross if r['step']]
    assert len(cross)==133 and len(ct)==128 and len(set(r['id']for r in cross))==133
    assert len({(r['T_K'],r['x_Au'],r['x_Ga'],r['x_In']) for r in tri+ct})==241
    for lab,group in [('table4',ct)]+[('table4_'+str(t),[r for r in ct if r['T_K']==t]) for t in TEMPS]+[
        (f'table4_{t}_{s}',[r for r in ct if r['T_K']==t and r['series']==s]) for t,s in sorted(prev)]:
        scores+=stats(lab,group,METHODS+('C2_anchored','C3_anchored'))
    scores+=stats('all_C54',tri+ct)
    scores+=stats('all_C54',tri+ct,weight='state')
    write('cross_section.csv',cross)
    detail={r['id']:r for r in old}
    merged=[]
    for r in originals:
        v=detail.get(r['code'])
        c2,c3=(v['C2_nominal'],v['C3_nominal']) if v else (r['C2_nominal'],r['C3_nominal'])
        merged.append(dict(id=r['code'],system=r['system'],form=r['form'],T_K=r['T'],H_archive=r['reference'],
                           C2_nominal=c2,C3_nominal=c3,origin='Ghasemi2014' if v else
                           ('legacy' if c2!='' or c3!='' else 'missing'),has_calphad=int(c2!='' or c3!='')))
    selected=[r for r in merged if r['has_calphad']]
    assert len(selected)==348 and len(set(r['system']for r in selected))==6
    write('published120.csv',calc);write('archive20.csv',old);write('scores.csv',scores)
    write('coverage427.csv',merged)
    print('C54',len(tri)+len(ct),'ternary rows, CALPHAD archive',len(selected),'of',len(merged))
    for r in scores:
        if r['selection'] in ['1223_II','all_C54'] and r['weight']=='row':
            print(r['selection'],r['method'],r['n'],round(r['MAE'],5),round(r['bias'],5))
if __name__=='__main__':main()
