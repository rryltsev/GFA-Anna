"""Re-run the local adapters for five historical datasets in an isolated directory."""
from pathlib import Path
import argparse,sys,subprocess,hashlib,os

def sha(p):
    with p.open('rb') as file:return hashlib.file_digest(file,'sha256').hexdigest()

def check(ok,msg):
    if not ok:raise ValueError(msg)

def manifest(path):
    return {name:digest for digest,name in (line.split('  ',1) for line in path.read_text('utf-8-sig').splitlines() if line)}

def run(lit,work):
    lit=lit.resolve();work=work.resolve();root=lit.parent
    check(work.is_relative_to(lit/'overnight'),'Keep working data inside literature_models/overnight')
    work.mkdir(parents=True,exist_ok=False)
    first=lit/'runs/R9/lit01'
    extra=lit/'assets/extra';m11=lit/'third/m11'
    checks=manifest(lit/'assets.sha256')
    for path in (extra/'zhou_check.py',extra/'prepare.py',extra/'replay.py',extra/'gong_replay.py',
                 extra/'analysis.zip',extra/'Gong.zip',extra/'zhou.npz',extra/'D_max/Data.mat',
                 extra/'D_max/CBNN_Dmax.mat',extra/'supp 1.xlsx',lit/'assets/xlit/m10.py'):
        check(sha(path)==checks[path.relative_to(lit).as_posix()],path.name)
    for name,digest in manifest(m11/'sources.sha256').items():check(sha(m11/name)==digest,name)
    check(sha(first/'labels.csv')==sha(lit/'control/labels.csv'),'Zhou control inputs')
    folders=[lit/'third/src',lit/'third/physics',lit/'second/src',root/'local_lib',lit/'packages',lit/'src',root]
    env=dict(os.environ,PYTHONUTF8='1',PYTHONPATH=os.pathsep.join(map(str,folders)),PYTHONDONTWRITEBYTECODE='1',
             MPLCONFIGDIR=str(work/'mpl'),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
    jobs={
       'M05':['-c','from pathlib import Path;import sys;sys.path.insert(0,sys.argv[1]);from zhou_check import check;check(Path(sys.argv[2]))',extra,work/'M05'],
       'M13':[extra/'replay.py','--out',work/'M13'],
       'M10':[lit/'assets/xlit/m10.py','--out',work/'M10'],
       'M11':[m11/'replay.py','--base',first,'--out',work/'M11'],
       'M09':[extra/'gong_replay.py','--data',first,'--out',work/'M09']}
    failures=[]
    for key,args in jobs.items():
        (work/key).mkdir()
        with (work/(key+'.log')).open('w',encoding='utf8') as f:
            status=subprocess.run([sys.executable,'-B',*args],cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT)
        if status.returncode:failures.append(key)
        print(key,'exit',status.returncode,flush=True)
    check(not failures,failures)
    subprocess.run([sys.executable,'-B',Path(__file__).resolve().with_name('order.py'),lit,work],cwd=root,env=env,check=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--work',type=Path,required=True)
    run(**vars(ap.parse_args()))
