"""Recalculate the model or just check and redraw saved results."""
import os,sys,subprocess,argparse
from pathlib import Path
base=Path(__file__).resolve().parent
def execute(task):
 print('>>',task,flush=True)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',PYTHONHASHSEED='0',PYTHONUTF8='1')
 subprocess.run([sys.executable,'-B',*task.split()],env=env,cwd=base,check=True)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--plots',action='store_true',help='Use existing grids and point solutions')
 a=p.parse_args()
 if not a.plots:
  for t in ['database.py','points.py A P X B R','grid.py A 240 1565','grid.py A 180 1566','grid.py A 180 1568','grid.py A 100 1073.15','grid.py P 80 1073.15','grid.py A 100 1293.15','grid.py P 100 1293.15','transition.py','control.py','thermo.py']:execute(t)
 for t in ['figcheck.py','collect.py','validate.py','plots.py','other_figs.py','web.py']:execute(t)
