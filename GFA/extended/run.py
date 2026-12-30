from pathlib import Path
import subprocess,os,sys
os.chdir(Path(__file__).resolve().parent)
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
 os.environ[key]='1'
os.environ['PYTHONUTF8']='1'
for name in ('init','roots_run','predict','evaluate','verify','figures'):
 print(name,flush=True)
 subprocess.run([sys.executable,name+'.py'],check=True)
print('OK')

