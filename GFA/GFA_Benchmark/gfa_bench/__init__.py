"""Local ternary glass benchmark. Use from the GFA_Benchmark directory."""
import os,sys
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
lib=Path(__file__).resolve().parents[1]/'local_lib'
if lib.is_dir() and str(lib) not in sys.path and 'train' not in sys.argv:sys.path.insert(0,str(lib))
