"""Run every calculation and independent validation from any current directory."""
import os
import sys
import subprocess
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O: assertions are part of the checks.")
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
base=Path(__file__).resolve().parent
for place, steps in [
        ('strategy',['antecedents','certificate . --out results','independent_cert','ch2_original',
                     'pilot','sector','compare','baseline','external','robustness','centres','displacement','validate']),
        ('ch2_audit',['check','round','careful','verify'])]:
    for step in steps:
        name,*args=step.split()
        print('Running',place,name,flush=True)
        subprocess.run([sys.executable,'-B',name+'.py',*args],env=env,cwd=base/place,check=True)
print('All calculations and checks completed.')
