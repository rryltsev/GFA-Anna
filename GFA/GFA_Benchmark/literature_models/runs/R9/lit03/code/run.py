"""Third-stage driver for literature model experiments. Run in the project, not in code/."""
from pathlib import Path as P
import argparse,os,sys,re,subprocess,shutil,platform,time
from datetime import datetime
import importlib.metadata as im
from zipfile import ZipFile
from xml.etree import ElementTree as ET
T=P(__file__).resolve().parent; L=T.parent; ROOT=L.parent
os.chdir(ROOT)
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
os.environ.update(PYTHONUTF8='1',MPLCONFIGDIR=str(L/'control/mpl'),CUBLAS_WORKSPACE_CONFIG=':4096:8')
paths=list(map(str,[T/'src',T/'physics',L/'second/src',ROOT/'local_lib',L/'packages',L/'src',ROOT]))
sys.path[:0]=paths;os.environ['PYTHONPATH']=os.pathsep.join(paths)
from dataio import sha,js,verify,dump,read,pd
runtime=P(os.environ.get('LIT_RUNTIME',str(P.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies')))
PY=[sys.executable,'-B']
runs=P('literature_models/runs')
def checked(folder):
    subprocess.run([*PY,L/'verify_run.py',folder],check=True)
def parents(base,prior):
    verify(base)
    for path in [base,prior]:checked(path)
    assert js(prior/'snapshot.json')['base_manifest']==sha(base/'manifest.sha256')
    for name in ['labels.csv','training_blocked.csv','config.json']:
        assert sha(base/name)==sha(prior/name),name
    c=js(base/'config.json')
    assert c['seeds']==[20261228,20261229,20261230] and c['grids']==[100,200,400]
    assert c['snapshot']!='R9' or not c['new_csv']
    return c
def snapshot(base,prior):
    raw=[p for part in ['papers','m11','z22','src','physics']for p in (T/part).rglob('*')
         if p.is_file()and not {'__pycache__','render','previews'}.intersection(p.parts)]
    raw.extend([T/'README.md',T/'run.py',L/'verify_run.py',L/'assets/xlit/M11_mmc1.docx'])
    raw.extend((L/'assets/xlit').glob('M10_*data2.csv'))
    for sub in ['src','second/src']:raw.extend((L/sub).glob('*.py'))
    return dict(base=os.path.relpath(base,ROOT),prior=os.path.relpath(prior,ROOT),
        base_manifest=sha(base/'manifest.sha256'),prior_manifest=sha(prior/'manifest.sha256'),
        files={p.relative_to(L).as_posix():sha(p) for p in sorted(raw)})
def execute(out,tag,args,office=False):
    log=out/'environment'/(tag+'.log');env=dict(os.environ)
    if office:env['PYTHONPATH']=''
    t=time.perf_counter();print('Running',tag,flush=True)
    with log.open('w',encoding='utf8')as f:
        print(datetime.now().astimezone().isoformat(),list(map(str,args)),file=f,flush=True)
        task=subprocess.run(args,env=env,stdout=f,stderr=subprocess.STDOUT)
        print('seconds',time.perf_counter()-t,'exit',task.returncode,file=f)
    if task.returncode:raise RuntimeError('Check '+str(log))
def steps(base,out):
    m=out/'methods'
    yield 'history','src/history_audit.py',['--base',base,'--out',m/'history']
    yield 'physics','physics/check.py',['--out',m/'physics']
    for k,script,opt in [('fields','src/physical3.py',['--maps']),('z22','z22/train.py',['--maps']),
                         ('z22','z22/verify.py',['--repeat']),('z22','z22/scale.py',[])]:
        yield k+'_'+P(script).stem,script,['--base',base,'--out',m/k,*opt]
    yield 'z22_history','z22/history.py',['--input',m/'history','--out',m/'z22/history']
    for file,opt in [('train',['--maps','--workers','3']),('replay',[]),('stability',[]),('check',['--repeat'])]:
        basearg=[]if file=='stability'else ['--base',base]
        yield 'm11_'+file,'m11/'+file+'.py',[*basearg,'--out',m/'m11',*opt]
def officecheck(out):
    with ZipFile(out/'GFA_LIT03_report.docx')as z:
        assert z.testzip()is None
        links=len(ET.fromstring(z.read('word/document.xml')).findall('.//{*}hyperlink'))
        assert links>=9
    with ZipFile(out/'GFA_LIT03_results.xlsx')as z:
        assert z.testzip()is None
        sheets=[name for name in z.namelist()if re.fullmatch(r'xl/worksheets/sheet[0-9]+\.xml',name)]
        assert len(sheets)==17
        formulas=0
        for sheet in sheets:
            tree=ET.fromstring(z.read(sheet))
            assert not tree.findall(".//{*}c[@t='e']")
            formulas+=len(tree.findall('.//{*}f'))
        assert formulas>0
    dump(out/'environment/office.json',dict(word_links=links,sheets=len(sheets),formulas=formulas,formula_errors=0))
def closeout(base,prior,out,snap):
    assert js(out/'environment/independent.json')['passed']
    m=out/'methods'
    assert js(m/'z22/checks.json')['passed'] and js(m/'m11/checks.json')['train_val_test_disjoint']
    history=js(m/'history/sources.json')
    assert history['sha256_gmr']==sha(T/'m11/GMR-Net.zip')
    assert history['sha256_z22']==sha(T/'papers/1-s2.0-S0022309322004422-mmc1.csv')
    assert all(sha(T/'papers'/k)==v['sha256']for k,v in history['article_files'].items())
    assert len(read(m/'physics/examples.csv'))==109 and read(m/'physics/vincent_choices.csv').match.all()
    assert len(read(m/'history/m11_table2.csv'))==78
    assert len(read(out/'papers.csv'))==5 and len(read(out/'download_first.csv'))==2
    officecheck(out)
    assert snapshot(base,prior)==snap
    for k,h in snap['files'].items():
        f=L/k
        if not k.startswith('third/')or f.suffix.lower() in ('.pdf','.zip','.csv'):continue
        dest=out/'code'/f.relative_to(T);dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(f,dest);assert sha(dest)==h
    for f in [T/'README.md',L/'verify_run.py']:shutil.copyfile(f,out/f.name)
    from torch_env import torch
    packages=['numpy','scipy','pandas','joblib','scikit-learn','xgboost','matplotlib','threadpoolctl']
    dump(out/'environment/versions.json',dict(python=sys.version,platform=platform.platform(),
        torch=torch.__version__,cuda=torch.version.cuda,gpu=torch.cuda.get_device_name()if torch.cuda.is_available()else None,
        dependencies={k:im.version(k)for k in packages}))
    files=sorted(p for p in out.rglob('*')if p.is_file())
    with (out/'manifest.sha256').open('x',encoding='utf8',newline='\n')as fp:
        for f in files:fp.write(sha(f)+'  '+f.relative_to(out).as_posix()+'\n')
    checked(out)
def main():
    if not __debug__:raise RuntimeError('Do not run with -O')
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['all','check','replay','verify','seal'])
    parser.add_argument('--id');parser.add_argument('--from-run',type=P)
    parser.add_argument('--base',type=P,default=runs/'R9/lit01')
    parser.add_argument('--prior',type=P,default=runs/'R9/lit02')
    a=parser.parse_args();base=a.base;prior=a.prior
    c=parents(base,prior);snap=snapshot(base,prior)
    if a.mode in ('verify','seal')and not a.id:parser.error('Provide --id')
    if a.mode=='replay'and not a.from_run:parser.error('Provide --from-run')
    name=a.id or 'lit03_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    assert all(re.fullmatch('[a-zA-Z0-9_-]+',x)for x in [c['snapshot'],name])
    out=runs/c['snapshot']/name
    print('Output',out,flush=True)
    if a.mode=='verify':
        checked(out);assert js(out/'snapshot.json')==snap;return
    subprocess.run([*PY,T/'z22/check_source.py'],check=True)
    if a.mode=='check':
        for tag,script,args in steps(base,out):
            assert (T/script).is_file()
            subprocess.run([*PY,T/script,'--help'],check=True,stdout=subprocess.DEVNULL)
            print(tag,'OK',flush=True)
        return
    if (out/'manifest.sha256').exists():raise FileExistsError('Sealed run')
    if a.mode=='seal':
        assert out.is_dir() and (out/'methods').is_dir()and sha(out/'labels.csv')==sha(base/'labels.csv')
        assert js(out/'config.json')==c
    else:
        out.mkdir(exist_ok=False,parents=True)
    env=out/'environment';env.mkdir(exist_ok=True)
    dump(out/'snapshot.json',snap)
    dump(env/'execution.json',dict(mode=a.mode,started=datetime.now().astimezone().isoformat(),
        from_run=a.from_run,source_manifest=sha(a.from_run/'manifest.sha256')if a.mode=='replay'else None,
        commands=[[str(q)for q in [*PY,T/script,*args]]for tag,script,args in steps(base,out)]))
    if a.mode=='replay':
        checked(a.from_run)
        assert js(a.from_run/'snapshot.json')==snap
        shutil.copytree(a.from_run/'methods',out/'methods')
    if a.mode=='all':
        (out/'methods').mkdir()
        for tag,script,args in steps(base,out):execute(out,tag,[*PY,T/script,*args])
    args=['--base',base,'--prior',prior,'--out',out]
    if a.mode!='seal':
        execute(out,'score',[*PY,T/'src/analyze.py',*args])
        execute(out,'catalog',[*PY,T/'src/catalog3.py','--prior',prior,'--out',out])
    execute(out,'independent',[*PY,T/'src/check_tables.py',*args,'--json',env/'independent.json'])
    if a.mode=='replay':
        results={}
        for k in ['predictions','by_series','by_system','summary','coverage','paired','area','funnel','contrasts','seeds','training_index','downloads','convergence','panels','sensitivity']:
            fn=k+'.csv';left=read(out/fn);right=read(a.from_run/fn)
            pd.testing.assert_frame_equal(left,right,check_exact=True)
            results[fn]=dict(rows=len(left),identical_bytes=sha(out/fn)==sha(a.from_run/fn))
        dump(env/'replay.json',results);print('Matched',len(results),'tables',flush=True)
    if a.mode!='seal':
        execute(out,'figure',[*PY,T/'src/figure.py',out])
        execute(out,'systems',[*PY,T/'src/systems_figure.py',out])
        execute(out,'word',[runtime/'python/python.exe','-B',T/'src/report3.py',out],True)
        execute(out,'book',[runtime/'node/bin/node.exe',T/'physics/workbook3.mjs',out],True)
    closeout(base,prior,out,snap)
if __name__=='__main__':main()
