"""Recalculate the six-pair Deffrennes RK model at the audited coordinates."""
from pathlib import Path
import csv, itertools, math, statistics as st

BASE=Path(__file__).resolve().parent
def read(filename):
    with (BASE/filename).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def write(filename, rows):
    with (BASE/filename).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k: format(v,'.11g') if isinstance(v,float) else v for k,v in row.items()})

coefs={r['System']:[float(r['a'+str(i)])/1000 for i in range(4)] for r in read('rk_subset.csv')}
assert len(coefs)==6
def rk(x):
    h=0.
    for a,b in itertools.combinations(x,2):
        i,j=sorted([a,b])
        h+=x[i]*x[j]*sum(c*(x[i]-x[j])**k for k,c in enumerate(coefs[i+'-'+j]))
    return h

def point(sys,r,x,obs,cal,variant,flag,keep,coord='nominal'):
    assert abs(sum(x.values())-1)<2e-8 and all(0<v<1 for v in x.values())
    assert all(rk({i:float(i==k) for i in x})==0 for k in x)
    d=rk(x)
    assert abs(d-rk(dict(reversed(list(x.items())))))<1e-10
    return dict(system=sys,code=r['code'],T_K=int(float(r['T_K'])),coord=coord,
                **{'x'+i:x.get(i,'') for i in ['Al','Cu','Ni','Zr']},
                screen=flag,subset=int(keep),CALPHAD_model=variant,H_exp=float(obs),H_CALPHAD=float(cal),H_RK=d,
                err_CALPHAD=float(cal)-float(obs),err_RK=d-float(obs))

def xyz(r,names):
    return {e:float(r['x'+e]) for e in names.split()}

def scores(rows,scope):
    assert len({r['code'] for r in rows})==len(rows)
    res=dict(system=rows[0]['system'],scope=scope,n=len(rows))
    for m in ['CALPHAD','RK']:
        errs=[r['err_'+m] for r in rows]
        res['MAE_'+m]=st.mean(map(abs,errs))
        res['bias_'+m]=st.mean(errs)
        res['RMSE_'+m]=math.sqrt(st.mean(v*v for v in errs))
    res['closer_CALPHAD']=sum(abs(r['err_CALPHAD'])<abs(r['err_RK']) for r in rows)
    return res

def main():
    an,cn,ac,extra,cell=[],[],[],[],[]
    models={r['code']:r for r in read('Hmix_forcedL.csv')}
    for r in read('AlNiZr_91.csv'):
        m=models[r['code']]
        assert m['status']==r['status']
        for k in ('xAl','xNi','xZr','Hexp_kJmol','T_K'):
            assert abs(float(m[k])-float(r[k]))<2e-7
        an.append(point('Al-Ni-Zr',r,xyz(r,'Al Ni Zr'),r['Hexp_kJmol'],m['A_Hmix_forcedL_kJmol'],'AN-A',r['status'],r['status']=='P'))
    for r in read('../CuNiZr/input/CuNiZr_119.csv'):
        cn.append(point('Cu-Ni-Zr',r,xyz(r,'Cu Ni Zr'),r['Hexp'],r['H_calc_A'],'CN-A',r['group'],r['group']=='L'))
    prior={r['code']:r for r in read('../AlCuZr/input/steps.csv') if r['flag']=='pending_phase'}
    for r in read('../AlCuZr/results/equilibrium.csv'):
        if r['geometry'] not in ('nominal','extra'):continue
        x={e:float(r[e]) for e in ['Al','Cu','Zr']}
        if r['geometry']=='nominal':
            p=prior[r['code']]
            assert max(abs(x[e]-float(p['x_'+e])) for e in x)<1e-8
            assert abs(float(r['H_L_kJmol'])-float(p['C3_1485']))<1e-5
            assert float(r['H_exp_nominal_kJmol'])==float(p['H_kJ_mol'])
            ac.append(point('Al-Cu-Zr',r,x,p['H_kJ_mol'],p['C3_1485'],'AC-C3',r['predicted'],r['predicted']=='L_only'))
        else:
            extra.append(point('Al-Cu-Zr',r,x,r['H_exp_nominal_kJmol'],r['H_L_kJmol'],'AC-C3',r['predicted'],False,'table5_extra'))
    for r in read('../CuNiZr/results/integral.csv'):
        if r['coord']=='cell':
            cell.append(point('Cu-Ni-Zr',r,xyz(r,'Cu Ni Zr'),r['Hexp'],r['H_A'],'CN-A','nominal_L',True,'cell800'))
    main_rows=an+cn+ac
    assert [len(s) for s in [an,cn,ac,extra,cell]]==[91,119,87,29,29]
    assert len(set(r['code'] for r in main_rows+extra))==326
    assert [sum(r['subset'] for r in s) for s in (an,cn,ac)]==[75,41,25]
    metrics=[]
    for s in [an,cn,ac]:
        for label,group in [('all',s),('selected',[r for r in s if r['subset']]),('other',[r for r in s if not r['subset']])]:
            metrics.append(scores(group,label))
    for sc,k,v in [('all','MAE_RK',7.7612145011),('selected','bias_RK',3.887278374),('all','MAE_CALPHAD',5.34654675)]:
        ref=next(m for m in metrics if m['system']=='Al-Cu-Zr' and m['scope']==sc)
        assert abs(ref[k]-v)<1e-5,ref
    sub=[r for r in cn if r['code'].startswith('CN-4.')]
    assert {r['code'] for r in sub}=={r['code'] for r in cell} and len(sub)==29
    metrics.extend([scores(sub,'CN4_nominal'),scores(cell,'CN4_cell800'),scores(extra,'AC5_extra')])
    write('points297.csv',main_rows)
    write('CN4_cell800.csv',cell)
    write('AC5_extra.csv',extra)
    write('metrics.csv',metrics)
    write('pilot.csv',[r for r in sub+cell if r['code'] in ['CN-4.04','CN-4.18','CN-4.32']])
    print('Verified',len(main_rows),'primary,',len(extra),'extra and',len(cell),'cell comparisons.')
if __name__=='__main__':main()
