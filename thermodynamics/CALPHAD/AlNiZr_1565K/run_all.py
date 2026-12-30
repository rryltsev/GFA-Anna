"""Последовательный пересчёт. Папка results/ и экспорт TDB будут перезаписаны."""
from pathlib import Path
import os,subprocess,sys
root=Path(__file__).resolve().parent
(root/'results').mkdir(exist_ok=True)
def run(name,*args):
 print('▶', name, *args, flush=True)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',PYTHONHASHSEED='0')
 subprocess.run([sys.executable,name+'.py',*args],cwd=root,env=env,check=True)
if __name__=='__main__':
 if '--plots' not in sys.argv:
  for m in 'ABCDE':
   run('points',m)
   run('cuts',m)
  run('grid','240','1200')
  for s in ('liquidus','checks','export_A'):run(s)
 for s in ('collect','enthalpy','plots','web','validate'):run(s)
