"""Verify Iwase et al. Table 4, including the archived Na-Tl composition.
No CALPHAD parameters are estimated or applied.
"""
import csv
from decimal import Decimal as D
from pathlib import Path

BASE=Path(__file__).resolve().parent

def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def check():
    ref, = [r for r in rows(BASE.parents[2]/'BinaryCALPHAD/comparison157.csv') if r['id']=='419']
    assert ref['pair']=='Na-Tl' and D(ref['xB'])==D('.5') and ref['T']==ref['T_file']=='673'
    t=rows(BASE/'Iwase1984_table4.csv')
    assert [D(r['x_Na']) for r in t]==[D(i)/10 for i in range(1,10)]
    out=[]
    for r in t:
        assert r['T_K']==ref['T']
        h,s,g=[D(r[k]) for k in ['H_kJ_mol','S_J_mol_K','G_kJ_mol']]
        pred=h-D(r['T_K'])*s/1000
        # Half-unit rounding in the last printed digit of each quantity.
        bound=D('0.005')*(2+D(r['T_K'])/1000)
        assert abs(pred-g)<=bound
        a=dict(x_Na=r['x_Na'],T_K=r['T_K'],H_minus_TS=pred,H_minus_TS_minus_G=pred-g,rounding_bound=bound,
               archive_id='',archive_H_minus_Iwase='',M_V2_minus_Iwase='',GRACE_archive_minus_Iwase='',RK_minus_Iwase='')
        if D(r['x_Na'])==1-D(ref['xB']):
            assert [r[k]for k in ['H_pm','S_pm','G_pm']]==['1.00','0.35','0.40']
            assert pred==D('-12.30475')
            a.update(archive_id='419',archive_H_minus_Iwase=D(ref['reference'])-h,
                     M_V2_minus_Iwase=D(ref['V2'])-h, GRACE_archive_minus_Iwase=D(ref['GRACE'])-h,
                     RK_minus_Iwase=D(ref['RK'])-h)
        out.append(a)
    with (BASE/'comparison.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(out[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(out)
    print('Maximum |H-TS-G| in kJ/mol:', max(abs(a['H_minus_TS_minus_G'])for a in out))
    print(out[4])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
