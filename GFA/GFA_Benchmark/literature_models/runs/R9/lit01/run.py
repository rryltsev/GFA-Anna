"""LIT-01. No code, weights or data are downloaded by the default pipeline."""
import os,sys,argparse,re,datetime
from pathlib import Path
HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
os.chdir(PROJECT)
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
os.environ['PYTHONUTF8']='1'
os.environ['MPLCONFIGDIR']=str(HERE/'control/mpl')
paths=[str(x)for x in [PROJECT/'local_lib',HERE/'packages',HERE/'src',PROJECT]]
sys.path[:0]=paths
os.environ['PYTHONPATH']=os.pathsep.join(paths)
from integrate import *
from catalog import registry
from predict import predict,extended
from area import score,areas
from funnel import funnel
from stress import stress
from supplement import extra_checks
def fetch(out):
    # Offline mirror: never re-resolve moving versions in the middle of a run.
    rows=[]
    for line in (L/'assets.sha256').read_text(encoding='utf8').splitlines():
        h,f=line.split('  ',1)
        if sha(L/f)!=h:raise RuntimeError('Unexpected source hash '+f)
        rows.append(dict(file=f,sha256=h,bytes=(L/f).stat().st_size))
    write(out/'environment/sources.csv',rows)
def release(c,out):
    extra_checks(c,out)
    for v in ['src','tests']:
        shutil.copytree(L/v,out/v,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
    for f in ['run.py','verify_run.py','new_data_template.csv','README.md','assets.sha256']:
        shutil.copyfile(L/f,out/f)
    dump(out/'config.json',c)
    for f in ['refit.log','chain.log','dry.log']:
        if (L/'control'/f).exists():shutil.copyfile(L/'control'/f,out/'environment'/('R9_'+f))
    with (out/'environment/versions.txt').open('w',encoding='utf8') as f:
        import importlib.metadata as im
        print(sys.version,platform.platform(),platform.processor(),file=f)
        for lib in ['numpy','pandas','scipy','scikit-learn','joblib','pyarrow','threadpoolctl','xgboost','matplotlib','python-docx','lxml','openpyxl','tabulate','pillow']:
            print(lib+'=='+im.version(lib),file=f)
    from report import create
    create(c,out)
    verify(out)
    paths=sorted(p for p in out.rglob('*') if p.is_file() and p.name!='manifest.sha256')
    (out/'manifest.sha256').write_text(''.join(sha(p)+'  '+p.relative_to(out).as_posix()+'\n' for p in paths),encoding='utf8')
    for line in (out/'manifest.sha256').read_text(encoding='utf8').splitlines():
        h,p=line.split('  ',1);assert sha(out/p)==h
    print('Verified',len(paths),'outputs',out)
def main():
    if not __debug__:raise RuntimeError('Run without -O. Integrity checks are mandatory.')
    ap=argparse.ArgumentParser()
    stages=['audit','fetch','reproduce','predict','score','report']
    ap.add_argument('mode',choices=stages+['all'])
    ap.add_argument('--config',type=P,default=L/'config.json')
    ap.add_argument('--id');ap.add_argument('--compare',type=P)
    a=ap.parse_args()
    if not a.id and a.mode not in ['all','audit']:ap.error('Supply --id for an existing audit')
    c=js(a.config);run=a.id or datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    for part in [c['snapshot'],run]:assert re.fullmatch(r'[A-Za-z0-9_-]+',part)
    assert c['grids']==[100,200,400] and c['seeds']==[20261228,20261229,20261230]
    out=L/'runs'/c['snapshot']/run
    if a.mode in ['all','audit']:out.mkdir(parents=True,exist_ok=False)
    elif (out/'manifest.sha256').exists():raise RuntimeError('Sealed run. Use a new run ID.')
    print(out,flush=True)
    for step in stages if a.mode=='all' else [a.mode]:
        if step!='audit':
            assert js(out/'snapshot.json')['config']==c
            verify(out)
        with (out/'run.log').open('a',encoding='utf8') as f:print(datetime.datetime.now().astimezone().isoformat(),step,file=f)
        if step=='audit':audit(c,out)
        if step=='fetch':fetch(out)
        if step=='reproduce':checks(c,out)
        if step=='predict':
            predict(c,out);extended(c,out);m13(c,out)
            sys.path.insert(0,str(L/'assets/xlit'))
            import z23
            z23.run(c,out,maps=True);combine(c,out)
        if step=='score':
            score(c,out);areas(c,out);funnel(c,out);stress(c,out)
            if a.compare:clean_compare(out,a.compare)
        if step=='report':
            registry(c,out);release(c,out)
if __name__=='__main__':main()
