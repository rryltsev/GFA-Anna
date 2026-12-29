"""Reproduce or verify the additional Ward seed study, from any working directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
L = HERE.parents[1]
ROOT = L.parent


def read_json(path):
    return json.loads((HERE/path).read_text(encoding='utf8'))


def verify():
    train = read_json('training.json')
    analyze = read_json('analysis.json')
    files = {L/name:h for name,h in train['input_sha256'].items()}
    files.update({HERE/name:h for name,h in analyze['outputs_sha256'].items()})
    files[HERE/'analyze.py'] = analyze['code_sha256']
    for p,h in files.items():
        if hashlib.sha256(p.read_bytes()).hexdigest()!=h:
            raise RuntimeError('File differs: '+str(p))
    if not all(analyze['outputs_sha256'][k]==v for k,v in train['output_sha256'].items()):
        raise RuntimeError('Training and analysis files do not agree')
    if train['replay_identical']!=11 or train['new']!=list(range(20261301,20261331)) or analyze['reference_max_abs']>=1.e-12:
        raise RuntimeError('Protocol checks failed')
    print(f'Verified {len(files)} input, code and result files.')


def run():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--verify',action='store_true',help='Only verify hashes. No model fitting.')
    group.add_argument('--analysis',action='store_true',help='Recompute summaries only.')
    args = parser.parse_args()
    if args.verify:
        return verify()
    env = os.environ.copy()
    env['PYTHONPATH'] = os.pathsep.join(str(L/p) for p in
        ['fourth/src','fourth/mesh','ward2018','third/src','third/physics','second/src',
         '../local_lib','packages','src','..'])
    scratch = HERE/'scratch'
    scratch.mkdir(exist_ok=True)
    env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
               TEMP=str(scratch),TMP=str(scratch),TMPDIR=str(scratch),PYTHONDONTWRITEBYTECODE='1')
    scripts = ['analyze.py'] if args.analysis else ['train.py','analyze.py']
    for script in scripts:
        subprocess.run([sys.executable,'-B',HERE/script],env=env,cwd=ROOT,check=True)
    verify()


if __name__=='__main__':
    run()
