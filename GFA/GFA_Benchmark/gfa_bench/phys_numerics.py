"""Conditioning diagnostics for W and W10. No experimental outcomes."""
import csv
import json
from pathlib import Path
import numpy as np
import pandas as pd
from engine.scalar import Problem, triangle
from .physics import predict_system, _stationary
from .phys_phases import phase_from_rows, add_phases


def _multistart(system,model):
    e = model['elements']
    h = model['heats']
    keys = [e[0]+'-'+e[1], e[0]+'-'+e[2], e[1]+'-'+e[2]]
    prob = Problem(dict(r_pm=dict(zip(e,model['radii'])),h_kJ_mol=dict(zip(keys,h))),system)
    for n in (200,400,800):
        grid = triangle(n)
        edge = grid.min(1)==0
        B = np.maximum(prob.B(grid),0.)
        for k in range(3):
            ij = [i for i in range(3) if i!=k]
            T = (np.eye(3)[ij]-np.eye(3)[k]).T
            a,b,d = (T.T@np.diag(prob.r)@T)[np.triu_indices(2)]
            alpha = (np.sqrt(a*d)-b)/(np.sqrt(a*d)+b)
            delta = grid[:,ij]-prob.o[ij]
            for sign in (1,-1):
                uv = np.prod(np.maximum(sign*delta,0.),axis=-1)
                for method,power in [('W',1/3),('Wa',alpha)]:
                    scores = B*uv**power
                    coarse = float(scores.max())
                    meta = dict(system=system,method=method,n=n,ref=e[k],side='rich' if sign<0 else 'poor',
                                coarse=coarse,max_edge=scores[edge].max(),power=power)
                    if coarse<=0:
                        yield dict(meta,start=0,status='nonpositive_sector')
                        continue
                    candidate = np.flatnonzero(scores>0)
                    for trial in range(1,6):
                        if not len(candidate):
                            break
                        best = candidate[np.argmax(scores[candidate])]
                        point = grid[best]
                        try:
                            info = _stationary(prob,T,ij,sign,power,point,coarse)
                        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:
                            info = dict(status=type(exc).__name__)
                        yield dict(meta,start=trial,x0=point.tolist(),**info)
                        candidate = candidate[(abs(grid[candidate]-point).max(1)>=.02-1.e-10)]


def _phase_check():
    cfg = json.loads(Path('engine/data/inputs.json').read_text(encoding='utf8'))
    with open('engine/data/phases.csv',encoding='utf-8-sig') as f:
        phases = list(csv.DictReader(f))
    for name in cfg['systems']:
        e = name.split('-')
        core = predict_system(e,cfg['r_pm'],cfg['h_kJ_mol'])
        formulas,Y = phase_from_rows(e,phases)
        sets = [('core','',Y)]
        for mode in ['binary','extended']:
            sets.append((mode,'',phase_from_rows(e,phases,mode=mode)[1]))
        for i in range(3,len(Y)):
            sets.append(('omit',formulas[i],np.delete(Y,i,axis=0)))
        for mode,omitted,points in sets:
            core['phases'] = np.unique(np.round(points,13),axis=0).tolist()
            add_phases(core)
            if mode=='core':
                baseline = np.array(core['centres']['W10'])
            for j,row in enumerate(core['details']['W10']):
                x = row.get('at_frac')
                shift = 50*abs(baseline[j]-x).sum() if x is not None and j<len(baseline) else None
                yield dict(system=name,mode=mode,omitted=omitted,n_phases=len(points),branch=j+1,
                           n_C0_peaks=len(core['details']['C0peaks']),shift_tv_atpct=shift,**row)


def run():
    models = json.loads(Path('data/solutions.json').read_text(encoding='utf-8-sig'))
    results = []
    for system,m in models.items():
        if any(m['status'][key].startswith('sector_failure') for key in ['W','Wa']) or (
                bool(m['centres']['W'])!=bool(m['centres']['Wcompat'])):
            results.extend(_multistart(system,m))
    checks = pd.DataFrame(results)
    checks.to_csv('outputs/phys_multistart.csv',index=False,lineterminator='\n')
    if len(checks):
        valid = checks[checks.status=='ok'].drop_duplicates(['system','method','n','ref','side'])
        print(valid.groupby(['system','method','n']).size().to_string())
    phases = pd.DataFrame(_phase_check())
    phases.to_csv('outputs/phys_phase_sensitivity.csv',index=False,lineterminator='\n')
    print(phases.groupby(['mode','status']).shift_tv_atpct.agg(['count','max','mean']))


if __name__=='__main__':
    run()
