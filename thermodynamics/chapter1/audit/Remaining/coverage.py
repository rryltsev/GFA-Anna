"""Extend the original 427-row inventory without counting exploratory estimates."""
from pathlib import Path
import csv
from collections import Counter

root = Path(__file__).resolve().parent

def read(name):
    with (root/name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def build():
    base = read('../AuGaIn/results/coverage427.csv')
    assert len(base) == len({r['id'] for r in base}) == 427
    assert sum(int(r['has_calphad']) for r in base) == 348
    y = {r['id']:r for r in read('YSystems/results/calc.csv')}
    fe = {r['id']:r for r in read('AlFeGe/results/diagnostic17.csv')}
    ag = {r['id']:r for r in read('AgLiSb/results/calc.csv')}
    published = {r['id']:r for r in read('AgLiSb/followup/results/calc.csv')}
    assert published.keys()==ag.keys()
    assert (len(y),len(fe),len(ag)) == (59,17,3)
    assert set(y)|set(fe)|set(ag) == {r['id'] for r in base if r['has_calphad']=='0'}
    for r in base:
        i = r['id']
        r.update(has_calphad_before_Ag=int(i not in fe and i not in ag),Y_phase_at_exp='',Y_status='',diagnostic_method='',diagnostic_H='',diagnostic_grid='')
        if i in y:
            a = y[i]
            assert (a['system'],a['T_K']) == (r['system'],r['T_K'])
            r.update(C2_nominal=a['C2_nominal'],origin='YSystems',has_calphad='1',
                     Y_phase_at_exp=a['phase_C2'],Y_status=a['status'])
        elif i in fe:
            a = fe[i]
            assert r['system']=='Al-Fe-Ge' and float(a['T_K'])==float(r['T_K'])
            r.update(diagnostic_method=a['model'],diagnostic_H=a['H_hybrid'],diagnostic_grid='exp')
        elif i in ag:
            a = ag[i]
            assert r['system']=='Ag-Li-Sb' and float(a['T'])==float(r['T_K'])
            b = published[i]
            assert b['status']=='published_binary_Muggianu' and b['H_exp']==a['H_exp'] and a['T']==b['T']
            r.update(C2_nominal=b['C2_nominal'],origin='AgLiSb_projected_Wang2014',has_calphad='1')
            r.update(diagnostic_method=a['status'],diagnostic_H=a['C2_exp'],diagnostic_grid='exp')
        assert bool(r['C2_nominal'] or r['C3_nominal']) == (r['has_calphad']=='1')
        assert bool(r['diagnostic_H']) == (r['has_calphad_before_Ag']==0)
    assert Counter(r['system'] for r in base if r['has_calphad']=='0')=={'Al-Fe-Ge':17}
    assert [sum(bool(r[k]) for r in base) for k in ('C2_nominal','C3_nominal')] == [348,272]
    assert sum(r['has_calphad_before_Ag'] for r in base)==407
    assert sum(int(r['has_calphad']) for r in base)==410
    return base

if __name__ == '__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    rows = build()
    p = root/'results'
    p.mkdir(exist_ok=True)
    with (p/'coverage427.csv').open('w',encoding='utf-8',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print('CALPHAD rows:',sum(int(r['has_calphad']) for r in rows),'of 427')
    # Independent liquid-only coverage keeps the previous classification for comparison.
    fege={r['id']:r for r in read('AlFeGe/liquid1978/results/calc.csv')}
    assert set(fege)=={r['id'] for r in rows if r['has_calphad']=='0'}
    full=[]
    for old in rows:
        r=dict(old)
        r['has_calphad_baseline']=r.pop('has_calphad')
        v=fege.get(r['id'])
        if v:
            assert r['system']=='Al-Fe-Ge' and r['T_K']==v['T_K']=='1740'
            assert float(r['H_archive'])==float(v['H_exp'])
            r.update(C2_nominal=v['C2_nominal'],origin='C2_AlFeGe_liquid_Erdelyi1978')
        r['has_liquid_model']=int(bool(r['C2_nominal'] or r['C3_nominal']))
        full.append(r)
    assert sum(r['has_liquid_model'] for r in full)==427
    assert sum(bool(r['C2_nominal']) for r in full)==365
    with (p/'coverage427_liquid.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(full[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(full)
    print('Published descriptions for the homogeneous liquid: 427 of 427, including 17 Fe-Ge liquid extrapolations')
