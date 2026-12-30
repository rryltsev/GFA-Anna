"""Offline acceptance chain. From GFA_Benchmark, local venv and local_lib. Never contacts a remote server."""
from pathlib import Path as P
import json,sys,os,subprocess,time
from datetime import datetime
D=P('round9/w16')
def run(record=False):
    stages=['round9.w15.check_stage --live',*(D.parent/'w15/replay.log').read_text(encoding='utf-8-sig').splitlines()[1:-1:2]]
    assert len(stages)==18 and stages[-1]=='round8.verify'
    env=os.environ.copy()
    env.update(PYTHONUTF8='1',PYTHONPATH=os.pathsep.join([str(P('local_lib').resolve()),str(P('.').resolve())]),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    t0=datetime.now().astimezone().isoformat();log=[]
    for m in stages:
        assert m.startswith('round9.')or m=='round8.verify'
        t=time.perf_counter()
        z=subprocess.run([sys.executable,'-B','-m',*m.split()],env=env,capture_output=True,encoding='utf8')
        if z.returncode:
            print(m,z.stdout[-850:],z.stderr[-1300:]);z.check_returncode()
        line=z.stdout.strip().splitlines()[-1]
        log.append(dict(module=m,returncode=z.returncode,last=line,seconds=round(time.perf_counter()-t,2)))
        print(m,line,flush=True)
    if record:
        p=D/'replay.json';assert not p.exists()
        p.write_text(json.dumps(dict(start=t0,finish=datetime.now().astimezone().isoformat(),stages=log),ensure_ascii=False,indent=2),encoding='utf8')
    print('Completed',len(log),'offline verification stages')
if __name__=='__main__':run('--record'in sys.argv)
