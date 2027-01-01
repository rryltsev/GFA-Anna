"""Check and cache pilot structure by hashes. All distances in angstroms, steps in fs."""
from pathlib import Path
import os, json, csv, hashlib
from concurrent.futures import ThreadPoolExecutor
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import phase_check as qc
D=Path(__file__).resolve().parents[1]
SRC=D/'completed/21591458/results'
OUT=D/'review/structure'
OUT.mkdir(exist_ok=True,parents=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,rows):
    with p.open('w',newline='',encoding='utf8')as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
def check(r):
    sid=r['id']
    rep=int(r['replica'])
    p=SRC/sid/f'r{rep}'
    a=p/'frames.npz'
    dn=read(p/'done.json')
    meta=read(p/'meta.json')
    checks=dict(**dn['hashes'],**{'initial.npz':meta['initial_sha256']})
    assert all(sha(p/n)==h for n,h in checks.items())
    assert meta['counts']=={e:int(r['N_'+e]) for e in ('Al','Ni','Zr')}
    assert meta['state_id']==sid and meta['replica']==rep and meta['seed']==int(r['seed'])
    assert meta['T_K']==1565 and meta['slot']==int(r['slot']) and meta['array_id']=='21591458'
    stride=2 if sid.startswith('REF-') or sid in ['AN-5.11','AN-4.05'] else 5
    dest=OUT/f"{sid}_r{rep}.json"
    keys=dict(hashes=checks,script=sha(Path(__file__)),phase=sha(Path(qc.__file__)),stride=stride)
    if dest.is_file() and read(dest)['cache']==keys:return read(dest)['row']
    with np.load(a,allow_pickle=False)as ar:
        steps=ar['step']
        assert np.array_equal(steps,np.arange(0,80001,100))
        f=ar['frac'];cells=ar['cell'];z=ar['Z']
        for i,name in [(0,'initial'),(-1,'final')]:
            with np.load(p/(name+'.npz'),allow_pickle=False) as st:
                assert all(np.isfinite(st[k]).all() for k in st.files)
                assert np.array_equal(z,st['Z']) and np.allclose(cells[i],st['cell'],rtol=0,atol=1e-9)
                assert np.allclose(f[i]@cells[i],st['pos'],rtol=0,atol=1e-8)
        obs={int(t['step']):float(t['V_A3']) for t in table(p/'thermo.csv')}
        assert np.allclose(np.linalg.det(cells[1:]),[obs[i]for i in steps[1:]],rtol=1e-9)
    info,seq=qc.analyze(a,stride)
    assert info['full_history'] and not info['warnings']
    info.pop('source')
    win=info['windows']
    prod=win['production']
    row=dict(**r,stride_fs=stride*100,max_jump=info['max_fractional_jump'],
             initial_cluster=seq[0]['largest_coherent_cluster'],
             melt_max=win['melt_tail']['max_cluster'],hold_max=win['relax_tail']['max_cluster'],
             n_prod=prod['snapshot_count'],max_cluster=prod['max_cluster'],
             end_cluster=seq[-1]['largest_coherent_cluster'],
             mean_ordered=800*prod['mean_coherent_fraction'],max_ordered=round(800*prod['max_coherent_fraction']),
             max_power=max(prod['mean_power'].values(),default=0),
             msd1=prod['msd']['1ps']['all_A2'],msd5=prod['msd']['5ps']['all_A2'],msd10=prod['msd']['10ps']['all_A2'],
             first_msd5=win['prod_first']['msd']['5ps']['all_A2'],last_msd5=win['prod_last']['msd']['5ps']['all_A2'])
    dest.write_text(json.dumps(dict(cache=keys,row=row,windows=info,order=seq),indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(sid,rep,'cluster',row['initial_cluster'],row['melt_max'],row['max_cluster'],'MSD1/5/10',*(round(row[k],3)for k in ['msd1','msd5','msd10']),flush=True)
    return row
if __name__=='__main__':
    assert __debug__
    slots=table(D/'inputs/slots.csv')
    usable=[r for r in slots if all((SRC/r['id']/('r'+r['replica'])/n).is_file() for n in ('frames.npz','initial.npz','final.npz','thermo.csv','done.json','meta.json'))]
    assert len(set(read(SRC/r['id']/('r'+r['replica'])/'meta.json')['initial_sha256']for r in usable))==len(usable)
    with ThreadPoolExecutor(max_workers=3)as pool:
        result=list(pool.map(check,sorted(usable,key=lambda r:not r['id'].startswith('REF-'))))
    save(OUT/'summary.csv',sorted(result,key=lambda r:int(r['slot'])))
    print('Analysed',len(result),'of',len(slots))
