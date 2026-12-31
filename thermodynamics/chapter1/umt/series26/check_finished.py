"""Check full extension replicas and export only the production window for scientific review."""
from pathlib import Path
from statistics import fmean
import csv,gzip,io,json,hashlib,sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'qc'))
from phase_check import analyze
OUT=ROOT/'verified'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def encode(rows):
    f=io.StringIO(newline='')
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return f.getvalue().encode('utf8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    if not __debug__:raise RuntimeError('Assertions required')
    sn=(ROOT/'latest_snapshot.txt').read_text().strip()
    tasks=read(ROOT/'snapshots'/sn/'dispatch.csv')
    output=[]
    for r in tasks:
        if r['status']!='COMPLETED':continue
        assert r['meta_checked']==r['completed_thermo']=='1' and r['exit_code']=='0:0'
        state,replica=r['id'],r['replica']
        p=ROOT/'completed'/'21572475'/'results'/state/('r'+replica)
        meta=json.loads((p/'meta.json').read_bytes())
        done=json.loads((p/'done.json').read_bytes())
        assert str(meta['state_id'])==state and str(meta['replica'])==replica
        assert done['step']==80000 and done['status']=='completed'
        for filename in ['thermo.csv','meta.json','frames.npz','final.npz']:
            assert sha(p/filename)==done['hashes'][filename]
        assert sha(p/'initial.npz')==meta['initial_sha256']
        info,seq=analyze(p/'frames.npz',10)
        assert info['full_history'] and info['last_step']==80000 and info['counts']==meta['counts']
        frames=[s for s in read(p/'thermo.csv') if s['stage']=='production']
        assert [int(s['step']) for s in frames]==list(range(50010,80001,10))
        enthalpy=[((float(s['Epot_eV'])+float(s['Ekin_eV']))*96.48533212331+
                    1.01325*float(s['V_A3'])*6.02214076e-5)/800 for s in frames]
        prod=info['windows']['production']
        msd=prod['msd'].get('10ps',{}).get('all_A2','')
        result=dict(id=state,replica=replica,step=done['step'],frames=len(frames),
                    T_K=fmean(float(s['T_K']) for s in frames),p_bar=fmean(float(s['p_bar']) for s in frames),
                    H_kJmol_atom=fmean(enthalpy),H_last15_minus_first15=fmean(enthalpy[1500:])-fmean(enthalpy[:1500]),
                    MSD10_A2=msd,max_cluster=prod['max_cluster'],warnings='|'.join(info['warnings']),
                    status='individual_replica_only',trajectory_sha256=info['sha256'],thermo_sha256=done['hashes']['thermo.csv'])
        print(result,flush=True)
        output.append(result)
        OUT.mkdir(exist_ok=True)
        stem=state+'_r'+replica
        info.pop('source',None)
        (OUT/(stem+'_phase.json')).write_text(json.dumps(info,indent=2,allow_nan=False),encoding='utf8')
        (OUT/(stem+'_order.csv')).write_bytes(encode(seq))
        (OUT/(stem+'_production.csv.gz')).write_bytes(gzip.compress(encode(frames),mtime=0))
    if output:(OUT/'replicas.csv').write_bytes(encode(output))
if __name__=='__main__':main()
