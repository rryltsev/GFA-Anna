"""One command for offline CPU replay. Do not run old MD drivers."""
import os,sys,subprocess
from pathlib import Path
here=Path(__file__).resolve().parent
work=Path(os.environ.get('GRACE_AUDIT_ROOT',here.parents[4])).resolve()/'grace_work'
if not __debug__:raise RuntimeError('Checks require Python without -O')
assert len(list((work/'miedema_pipline/stucture/md_triple').glob('*/*.traj')))==214
assert len(list((work/'extension').rglob('frames.npz')))==93
os.environ['OPENBLAS_NUM_THREADS']='1'
for name in ['frames.py','audit.py','crystals.py','compare.py','local_frames.py','supplement.py','frame_diagnostics.py','plots.py','singlepoint.py','prepare_pairs.py','tests/test_audit.py','manifest.py']:
    print(name,flush=True)
    subprocess.run([sys.executable,'-B',str(here/name)],check=True)
