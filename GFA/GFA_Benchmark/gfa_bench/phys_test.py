"""Run from GFA_Benchmark: python -m gfa_bench.phys_test.

Uses historical centre/parameter files only. Never reads an outcome column.
"""
from pathlib import Path
import csv
from itertools import permutations, combinations
import json
from time import perf_counter
import numpy as np
from .physics import predict_system, score_compositions, w10_lower_bound
from .phys_phases import phase_from_rows


def rows(path):
    with open(path,encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def compare(pred, reference, context, tol=2.e-8):
    pred = np.asarray(pred).reshape(-1,3)
    ref = np.asarray(reference).reshape(-1,3)
    assert pred.shape==ref.shape, (context,pred,ref)
    err = float(abs(pred-ref).max()) if len(ref) else 0.
    assert err<=tol, (context,err,pred,ref)
    return err


def run():
    if not __debug__:
        raise RuntimeError('Run tests without -O')
    cfg = json.loads(Path('engine/data/inputs.json').read_text())
    p = json.loads(Path('inputs/pilot_properties.json').read_text())
    phase_rows = rows('engine/data/phases.csv')
    ref = rows('reference/shortlist.csv')
    roots = rows('engine/data/A0_roots.csv')
    sector = rows('engine/data/sector_roots.csv')
    old_panel = rows('outputs/chemistry_panel.csv')
    pilot = rows('outputs/pilot_roots.csv')
    hist = dict(max_centre_abs_error=0., max_permutation_abs_error=0.,
                n_systems=len(cfg['systems']), n_permutations=0)
    rng = np.random.default_rng(20261228)
    x = rng.dirichlet([1,1,1],31)
    for name in cfg['systems']:
        e = name.split('-')
        names, y = phase_from_rows(e, phase_rows)
        m = predict_system(e,cfg['r_pm'],cfg['h_kJ_mol'],y,prior=True)
        json.dumps(m, allow_nan=False)
        for key in ['W','H','W10','A0','Wa']:
            if key=='A0':
                table = [s for s in roots if s['system']==name and int(s['rank'])<=2]
            elif key=='Wa':
                table = [s for s in sector if s['system']==name and s['mode']=='alpha' and int(s['rank'])<=2]
            else:
                table = [s for s in ref if s['system']==name and s['method']==key and s['interior']=='1']
            table.sort(key=lambda t:int(t.get('rank',t.get('branch'))))
            expected = [np.array(row['at'].split('/'),float)/100 for row in table]
            err = compare(m['centres'][key],expected,(name,key))
            hist['max_centre_abs_error'] = max(hist['max_centre_abs_error'],err)
        scores = score_compositions(x,m)
        assert np.all(np.asarray(m['centres']['H'])<=2-np.sqrt(2)+1.e-10)
        for point,d in zip(x,scores['W10']):
            assert w10_lower_bound(m['centres']['W'],[point]) <= -d+1.e-6
        for perm in permutations(range(3)):
            elements = [e[j] for j in perm]
            q = predict_system(elements,cfg['r_pm'],cfg['h_kJ_mol'], y[:,perm],prior=True)
            hist['n_permutations'] += 1
            for key,v in m['centres'].items():
                arr = np.asarray(q['centres'][key]).reshape(-1,3)[:,np.argsort(perm)]
                err = compare(v,arr,(name,key,perm),tol=2.e-7)
                hist['max_permutation_abs_error'] = max(hist['max_permutation_abs_error'],err)
            ranked = score_compositions(x,q,elements=e)
            for key in set(scores)-{g+str(i) for g in ['plus','minus'] for i in [1,2,3]}:
                assert np.allclose(scores[key],ranked[key],atol=2.e-5,rtol=0,equal_nan=True),(name,key)
    hist['n_pilot_roots'] = 0
    for name,leader,bound in [('Mg-Nd-Ni',[.65,.15,.20],52.93),('Cu-Pd-Si',[.06,.775,.165],29.87)]:
        m = predict_system(name,p['r_pm'],p['h_kJ_mol'],prior=True,free_energy=True)
        json.dumps(m, allow_nan=False)
        assert abs(w10_lower_bound(m['centres']['W'],[leader])-bound)<.005
        for key in ['A0','F_1300','F2_1300','F_1600','F2_1600']:
            wanted = [np.array(t['at'].split('/'),float)/100 for t in pilot
                      if t['system']==name and t['method']==key and int(t['rank'])<=2]
            compare(m['centres'][key],wanted,(name,key))
            hist['n_pilot_roots'] += len(wanted)
    hist['panel'] = dict(n=0,W=0,H=0,Wcompat=0,common=0)
    for row in old_panel:
        name = row['system']
        m = predict_system(name,p['r_pm'],p['h_kJ_mol'])
        json.dumps(m, allow_nan=False)
        hist['panel']['n'] += 1
        for key in ['Wcompat','H','W']:
            hist['panel'][key] += int(len(m['centres'][key])==2)
        hist['panel']['common'] += int(len(m['centres']['Wcompat'])==len(m['centres']['H'])==2)
        for key in ['Wcompat','H']:
            wanted = [np.array(row[key[0]+str(i)].split('/'),float)/100 for i in [1,2] if row[key[0]+str(i)]]
            compare(m['centres'][key],wanted,(name,key))
    assert hist['panel']['n']==120
    assert hist['panel']['Wcompat']==106 and hist['panel']['H']==104 and hist['panel']['common']==92
    # Unavailable h must not be mistaken for zero.
    e = ['Ti','Cu','Zr']
    no_zero = {k:v for k,v in p['h_kJ_mol'].items() if v!=0}
    m = predict_system(e,p['r_pm'],no_zero)
    assert not m['centres']['W']
    assert np.isnan(score_compositions(x,m)['negP']).all()
    zero = predict_system(e,p['r_pm'],p['h_kJ_mol'])
    assert np.isfinite(score_compositions(x,zero)['negP']).all()
    assert m['cache_key']!=zero['cache_key']
    for bad in [[[50,20,30]], [[.6,.4,.1]], [[.6,.5,-.1]], [[np.nan,.2,.8]]]:
        try:
            score_compositions(bad,m)
        except ValueError:
            continue
        raise AssertionError('Expected a composition error')
    return hist


if __name__=='__main__':
    start=perf_counter()
    hist=run()
    result=json.dumps(hist,indent=2)
    Path('outputs/phys_validation.json').write_text(result+'\n',encoding='utf8')
    print(result, '\nElapsed, seconds',perf_counter()-start)
