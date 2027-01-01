"""Al-Ni-Zr pilot. Run python -I -B compare9.py [--write] from any directory."""
from pathlib import Path
import argparse, csv, io, math, sys
from statistics import fmean,median
HERE=Path(__file__).resolve().parent
D=HERE.parent
T=D/'review/thermal'
A=D.parents[1]/'audit/ChapterComparison'
sys.path.insert(0,str(A))
from compare import cal, prediction, miedema
ELS=('Al','Ni','Zr')
MODELS=('GRACE','Miedema_V2','Deffrennes_V2_RK','CALPHAD_A')

def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def idx(items,k='id'):
    lookup={r[k]:r for r in items}
    assert len(items)==len(lookup)
    return lookup

def table(name,data,write):
    f=io.StringIO(newline='')
    w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
    w.writeheader()
    for row in data:
        w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in row.items()})
    p=HERE/name
    if write:p.write_bytes(f.getvalue().encode())
    else:
        # float summation changed in Python 3.12. Compare numerically after CSV rounding.
        src=rows(p)
        assert len(src)==len(data) and list(src[0])==list(data[0]),name
        for ref,r in zip(src,data):
            for k,v in r.items():
                if isinstance(v,float):
                    assert math.isclose(float(ref[k]),v,abs_tol=1e-9,rel_tol=1e-10),(name,k)
                else:assert str(v)==ref[k],(name,k)

def near(a,b,eps=1e-7):
    assert abs(float(a)-float(b))<=eps,(a,b)

def static(x):
    return dict(Miedema_V2=miedema(x),Deffrennes_V2_RK=prediction(x),CALPHAD_A=cal(x,1565))

def main(write):
    if not __debug__:raise ValueError('Assertions required')
    nom=idx(rows(A/'input/nominal297.csv'),'code')
    cells=idx(rows(A/'input/AN91.csv'),'code')
    states=idx(rows(D/'inputs/states.csv'))
    plan={k:v for k,v in states.items() if v['stage']=='A_pilot'}
    measured=idx(rows(T/'mixtures.csv'))
    replicas=rows(T/'replicas.csv')
    cov=idx(rows(T/'covariance.csv'))
    assert len(states)==12 and len(plan)==9 and plan.keys()==measured.keys()==cov.keys()
    assert len(replicas)==36 and all(v['status']=='complete' for v in replicas)
    assert {(v['id'],v['replica']) for v in replicas}=={(k,str(i))for k in states for i in (1,2,3)}
    assert not any(r['flags'] for r in replicas if r['id'].startswith('REF-'))
    result=[];rounding=[]
    for k,p in plan.items():
        a=nom[k];m=measured[k]
        assert a['system']=='Al-Ni-Zr' and a['screen']==p['phase_screen']=='P' and a['subset']=='1'
        assert a['T_K']==p['T_K']==cells[k]['T_K']=='1565' and a['CALPHAD_model']=='AN-A'
        n={'N_'+e:int(p['N_'+e])for e in ELS}
        assert sum(n.values())==800 and all(int(cells[k][s])==v for s,v in n.items())
        x={e:n['N_'+e]/800 for e in ELS}
        x0={e:float(a['x'+e])for e in ELS}
        near(sum(x0.values()),1)
        for e in ELS:
            near(m[e],x[e]);near(x0[e],p[e+'_nominal'])
        h=float(a['H_exp']);near(h,p['H_exp_nominal']);near(h,m['H_exp_nominal'])
        v=static(x);base=static(x0)
        for j,col in zip(MODELS[1:],['H_M_liq','H_RK','H_CALPHAD']):
            near(base[j],a[col],1.e-5)
        near(v['CALPHAD_A'],p['CALPHAD_A_cell'],1.e-6)
        near(v['Deffrennes_V2_RK'],p['Deffrennes_RK_cell'],1.e-6)
        sem=float(m['sem']);near(sem*sem,cov[k][k],1.e-10)
        flags=' | '.join('r'+s['replica']+' '+s['flags']for s in replicas if s['id']==k and s['flags'])
        row=dict(id=k,run=int(k[3]),T_K=1565,**n,experiment=h,GRACE=float(m['dH']),SEM=sem,**v,flags=flags,
                 q_Ni_nominal=float(p['q_Ni_nominal']),**{'x_'+e+'_nominal':x0[e]for e in ELS},
                 **{'x_'+e+'_cell':x[e]for e in ELS})
        for j in MODELS:row['error_'+j]=row[j]-h
        row['closest']=min(MODELS,key=lambda j:abs(row['error_'+j]))
        result.append(row)
        for j in MODELS[1:]:
            rounding.append(dict(id=k,method=j,nominal=base[j],cell=v[j],cell_minus_nominal=v[j]-base[j]))
    assert len({tuple(r['N_'+e]for e in ELS) for r in result})==9
    assert {r['id'] for r in result if r['flags']}=={'AN-5.11','AN-3.05','AN-3.32'}
    table('models9.csv',result,write)
    table('rounding.csv',rounding,write)
    groups={'all9':result,'without_flags':[r for r in result if not r['flags']],
            'without_run5':[r for r in result if r['run']!=5],
            'q064':[r for r in result if r['q_Ni_nominal']==.64],
            'q036':[r for r in result if r['q_Ni_nominal']==.36]}
    for i in range(1,6):
        groups['run'+str(i)]=[r for r in result if r['run']==i]
    metrics=[]
    for group,sample in groups.items():
        for j in MODELS:
            err=[r['error_'+j] for r in sample]
            worst=max(sample,key=lambda r:abs(r['error_'+j]))
            metrics.append(dict(sample=group,method=j,n=len(err),MAE=fmean(map(abs,err)),
                       RMSE=math.sqrt(fmean(e*e for e in err)),bias=fmean(err),median_AE=median(map(abs,err)),
                       max_AE=max(map(abs,err)),worst=worst['id'],closest_n=sum(r['closest']==j for r in sample)))
    table('metrics.csv',metrics,write)
    points=idx(result)
    pairs=[]
    for rec in rows(T/'pairs.csv'):
        l,r=rec['left'],rec['right']
        near(cov[l][r],cov[r][l],1.e-12)
        err=math.sqrt(float(cov[l][l])+float(cov[r][r])-2*float(cov[l][r]))
        delta={j:points[l][j]-points[r][j] for j in ('experiment',*MODELS)}
        near(err,rec['SEM_difference']);near(delta['experiment'],rec['experiment_difference'])
        near(delta['GRACE'],rec['GRACE_difference'])
        pairs.append(dict(left=l,right=r,substitutions=sum(abs(points[l]['N_'+e]-points[r]['N_'+e])for e in ELS)//2,
                          **delta,SEM_GRACE_difference=err))
    assert len(pairs)==3
    table('pairs.csv',pairs,write)
    print('Verified 9 pilot cells, 4 models, 3 pairs, 36 trajectories and 27 cell shifts.')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
