"""Second-queue runner. Called from GFA_Benchmark, all targets below literature_models/runs."""
import os,sys,subprocess,shutil,json,hashlib,time,re,argparse,platform
from pathlib import Path as P
from datetime import datetime
from zipfile import ZipFile
from xml.etree import ElementTree as ET
S=P(__file__).resolve().parent;L=S.parent;ROOT=L.parent
os.chdir(ROOT)
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
os.environ.update(PYTHONUTF8='1',MPLCONFIGDIR=str(L/'control/mpl'),CUBLAS_WORKSPACE_CONFIG=':4096:8')
paths=[ROOT/'local_lib',L/'packages',L/'src',S/'src',ROOT]
sys.path[:0]=list(map(str,paths));os.environ['PYTHONPATH']=os.pathsep.join(map(str,paths))
from dataio import js,sha,write,verify,dump,read
from catalog2 import catalog
from evaluate import RUNS
RUNTIME=P(os.environ.get('LIT_RUNTIME',str(P.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies')))
def check_base(base):
    verify(base)
    subprocess.run([sys.executable,'-B',L/'verify_run.py',base],check=True)
    d=read(base/'labels.csv')
    assert d.obs_id.is_unique
    assert js(base/'config.json')['seeds']==[20261228,20261229,20261230]
    assert js(base/'config.json')['grids']==[100,200,400]
    assert js(base/'snapshot.json')['observations']==len(d)
    for s in d.system.unique():
        for n in (100,200,400):
            assert (base/'maps'/f'{s}_{n}.npz').is_file()
def runtask(out,label,args,office=False):
    path=out/'environment'/(label+'.log')
    env=dict(os.environ)
    if office:env['PYTHONPATH']=''
    t=time.perf_counter()
    print('Running',label,flush=True)
    with path.open('w',encoding='utf8')as f:
        print(datetime.now().astimezone().isoformat(),[str(x)for x in args],file=f,flush=True)
        r=subprocess.run(args,env=env,stdout=f,stderr=subprocess.STDOUT)
        print('seconds',time.perf_counter()-t,'exit',r.returncode,file=f)
    if r.returncode:raise RuntimeError('Check '+str(path))
def plans(base,out):
    py=[sys.executable,'-B']
    df=read(base/'labels.csv');t=read(base/'training_blocked.csv');elements=sorted({e for x in list(df.system)+list(t.system)for e in x.split('-')})
    extra=[] if js(base/'config.json')['snapshot']=='R9' else ['--extra-elements',*elements]
    steps=[('controls','src/complements.py',['--maps']),('cnn','src/cnn_control.py',['--maps']),
           ('z23','src/z23_replay.py',['--maps']),('d20','d20/train.py',['--maps']),
           ('d20','d20/audit.py',['--repeat']),('m08','m08/train.py',['--maps']),
           ('m08','m08/verify.py',['--maps']),('m08vec','m08/train.py',['--mat2vec']),
           ('m08vec','m08/verify.py',['--mat2vec']),('m10','m10/train.py',['--maps','--rf-maps',*extra]),
           ('m10','m10/verify.py',['--maps','--refit'])]
    for k,script,opt in steps:
        yield k+'_'+P(script).stem,[*py,S/script,'--base',base,'--out',out/'methods'/k,*opt]
def snapshot(base):
    items=[S/'run.py',S/'README.md']
    for part in ['m08','m10','d20','src']:
        items.extend(f for f in (S/part).iterdir() if f.is_file())
    return dict(base=os.path.relpath(base,ROOT),base_manifest=sha(base/'manifest.sha256'),config=js(base/'config.json'),files={f.relative_to(S).as_posix():sha(f)for f in items})
def prepare(base,out):
    check_base(base);out.mkdir(exist_ok=False,parents=True);(out/'environment').mkdir();(out/'methods').mkdir()
    dump(out/'snapshot.json',snapshot(base))
def reports(out):
    runtask(out,'word',[RUNTIME/'python/python.exe','-B',S/'src/documents2.py',out],True)
    runtask(out,'book',[RUNTIME/'node/bin/node.exe',S/'m08/workbook2.mjs',out],True)
def seal(base,out):
    check_base(base)
    st=js(out/'snapshot.json');assert st==snapshot(base)
    for key,h in st['files'].items():
        path=out/'code'/key;path.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(S/key,path);assert sha(path)==h
    for p in [S/'README.md',L/'verify_run.py']:shutil.copyfile(p,out/p.name)
    assert js(out/'environment/independent.json')['passed']
    for k in ['m08','m08vec','m10','d20','controls','cnn']:
        f=read(out/'methods'/k/'seeds.csv')
        src=read(out/'seeds.csv');keys=['obs_id','seed','model_id','fold']
        a=f.merge(src,on=keys,validate='one_to_one',suffixes=('','_all'))
        import numpy as np
        assert len(a)==len(f) and a.status.eq(a.status_all).all()
        np.testing.assert_allclose(a.pred_mm,a.pred_mm_all,rtol=1.e-12,equal_nan=True)
    for k in ['m08','m08vec','m10']:
        assert read(out/'methods'/k/'replay.csv').status.eq('ok').all()
    r=out/'methods/m10/replay_refit.csv'
    if not r.is_file():r=r.with_name('replay.csv')
    f=read(r)
    assert f.status.eq('ok').all() and set(f[f.check=='retrain'].model_id)=={'M10_DPN','M10_RF'}
    assert js(out/'methods/d20/checks.json')['controls']['test_label_scramble_equal']
    checks={}
    for suffix in ['downloads','report']:
        with ZipFile(out/f'GFA_LIT02_{suffix}.docx')as z:
            assert z.testzip()is None
            tree=ET.fromstring(z.read('word/document.xml'))
            links=len(tree.findall('.//{*}hyperlink'))
            assert links>=6;checks[suffix+'_links']=links
    with ZipFile(out/'GFA_LIT02_results.xlsx')as z:
        assert z.testzip()is None
        tabs=[k for k in z.namelist() if re.fullmatch(r'xl/worksheets/sheet[0-9]+\.xml',k)]
        assert len(tabs)==14
        formulas=0
        for k in tabs:
            tree=ET.fromstring(z.read(k))
            assert not tree.findall(".//{*}c[@t='e']")
            formulas+=len(tree.findall('.//{*}f'))
        checks.update(sheets=len(tabs),formulas=formulas,formula_errors=0)
    dump(out/'environment/office.json',checks)
    import importlib.metadata as im
    from torch_env import torch
    dump(out/'environment/versions.json',dict(python=sys.version,platform=platform.platform(),torch=torch.__version__,cuda=torch.version.cuda,gpu=torch.cuda.get_device_name()if torch.cuda.is_available()else None,dependencies={k:im.version(k)for k in ['numpy','scipy','pandas','joblib','scikit-learn','xgboost','openpyxl','threadpoolctl']}))
    paths=sorted(f for f in out.rglob('*')if f.is_file() and f!=out/'manifest.sha256')
    (out/'manifest.sha256').write_text(''.join(sha(f)+'  '+f.relative_to(out).as_posix()+'\n' for f in paths),encoding='utf8')
    subprocess.run([sys.executable,'-B',out/'verify_run.py',out],check=True)
def validate(base,out):
    runtask(out,'independent',[sys.executable,'-B',S/'src/independent.py','--base',base,'--out',out,'--json',out/'environment/independent.json'])
def main():
    if not __debug__:raise RuntimeError('Do not use -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['all','check','replay','seal','verify'])
    ap.add_argument('--base',type=P,default=P('literature_models/runs/R9/lit01'));ap.add_argument('--id');ap.add_argument('--from-run',type=P)
    a=ap.parse_args();base=a.base;c=js(base/'config.json')
    assert re.fullmatch(r'[A-Za-z0-9_-]+',c['snapshot'])
    if a.mode=='check':
        check_base(base);print('Source plan',len(list(plans(base,P('target')))));return
    if a.mode in ('verify','seal') and not a.id:ap.error('--id is required')
    name=a.id or 'lit02_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    assert re.fullmatch(r'[A-Za-z0-9_-]+',name)
    out=P('literature_models/runs')/c['snapshot']/name
    print('Output',out,flush=True)
    if a.mode=='verify':
        subprocess.run([sys.executable,'-B',L/'verify_run.py',out],check=True)
        assert js(out/'snapshot.json')['base_manifest']==sha(base/'manifest.sha256')
        check_base(base);return
    if (out/'manifest.sha256').exists():raise FileExistsError('Sealed run')
    if a.mode=='seal':
        assert out.is_dir()and js(out/'snapshot.json')==snapshot(base)
        validate(base,out);seal(base,out);return
    prepare(base,out)
    if a.mode=='replay':
        if not a.from_run:ap.error('Use --from-run')
        assert js(a.from_run/'snapshot.json')['base_manifest']==sha(base/'manifest.sha256')
        subprocess.run([sys.executable,'-B',L/'verify_run.py',a.from_run],check=True)
        shutil.copytree(a.from_run/'methods',out/'methods',dirs_exist_ok=True)
    else:
        for label,args in plans(base,out):runtask(out,label,args)
    runtask(out,'score',[sys.executable,'-B',S/'src/evaluate.py','--base',base,'--root',out/'methods','--out',out])
    catalog(base,out);validate(base,out)
    if a.mode=='replay':
        import pandas as pd
        for k in ['predictions','summary','area','paired','funnel','by_series','coverage','seeds']:
            pd.testing.assert_frame_equal(read(out/(k+'.csv')),read(a.from_run/(k+'.csv')),check_exact=True)
    reports(out);seal(base,out)
if __name__=='__main__':main()
