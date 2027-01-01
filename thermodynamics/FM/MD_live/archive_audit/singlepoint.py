"""Input preparation, optional future single-point engine checks. No MD or submission."""
import argparse
from frames import *
def prepare(dst):
    from ase.io import read,write
    dst.mkdir(parents=True,exist_ok=True)
    for r in read_table():
        f=ROOT/r['melt_cache']
        if r['part'] in ('Cu','Ni','Zr'):
            f=M/'stucture/md_triple/pure'/f"{r['part']}_1568K.traj"
            indices=[0,150,300]
        else:indices=[0]
        for i in indices:
            a=read(f,index=i,format='traj')
            np.savez(dst/((r['archive_id'] or r['part'])+'_'+str(i)+'.npz'),
              pos=a.positions,Z=a.numbers,cell=a.cell.array,p=a.get_momenta(),mass=a.get_masses(),
              e=a.get_potential_energy(),forces=a.get_forces(),stress=a.get_stress(),source=sha(f))
def read_table():
    return [r for r in read(OUT/'lineage.csv') if r['priority']=='0']
def compare(dst,kind,weights,device):
    from ase import Atoms
    if kind=='runtime':
        import grace_runtime as gr
        assert sha(weights)==load(C/'protocol.json')['model_sha256']
        calculator=gr.GRACERuntimeCalculator(str(weights),device=device,num_threads=8)
    else:
        from tensorpotential.calculator import TPCalculator
        hashes={v.split()[1].split('/GRACE-2L-OMAT-large-ft-AM/')[-1]:v.split()[0] for v in (W/'remote.txt').read_text(encoding='utf8').splitlines() if '/md_project/model/' in v}
        assert len(hashes)==6 and all(sha(weights/k)==v for k,v in hashes.items())
        calculator=TPCalculator(str(weights))
    rows=[]
    for p in sorted(dst.glob('*.npz')):
        with np.load(p) as t:
            a=Atoms(numbers=t['Z'],positions=t['pos'],cell=t['cell'],pbc=True,masses=t['mass'],momenta=t['p'])
            a.calc=calculator
            for trial in range(2):
                calculator.reset()
                de=(a.get_potential_energy()-t['e'])/len(a)
                df=a.get_forces()-t['forces']
                ds=a.get_stress()-t['stress']
                rows.append(dict(frame=p.name,trial=trial,backend=str(getattr(calculator,'backend',type(calculator).__name__)),E_meV_atom=de*1000,rms_force=np.sqrt(np.mean(df**2)),max_atom_force=np.linalg.norm(df,axis=1).max(),stress_diff_GPa=(ds/GPa).tolist(),delta_p_bar=-ds[:3].mean()/GPa*1e4))
    print(json.dumps(rows,indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--evaluate',choices=['runtime','savedmodel'])
    ap.add_argument('--weights',type=Path)
    ap.add_argument('--device',default='cpu')
    args=ap.parse_args()
    if args.evaluate:
        if not args.weights:ap.error('provide verified weights')
        compare(W/'points',args.evaluate,args.weights,args.device)
    else:prepare(W/'points')
