"""LIT04 driver. Invoke under the project's Python interpreter using -B."""
import sys,os,shutil,subprocess,platform,time,re,argparse,importlib.metadata as im
from datetime import datetime
from pathlib import Path as P
from zipfile import ZipFile
from xml.etree import ElementTree as ET
Q=P(__file__).resolve().parent;L=Q.parent;W=L/'ward2018';ROOT=L.parent;os.chdir(ROOT)
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
paths=list(map(str,[Q/'src',Q/'mesh',W,L/'third/src',L/'third/physics',L/'second/src',ROOT/'local_lib',L/'packages',L/'src',ROOT]))
os.environ.update(PYTHONUTF8='1',PYTHONPATH=os.pathsep.join(paths),MPLCONFIGDIR=str(L/'control/mpl'))
sys.path[:0]=paths
from dataio import js,sha,verify,read,dump,np,pd
RT=Q/'runtime';JDK=RT/'jdk1.8.0_514';RUNS=P('literature_models/runs');PY=[sys.executable,'-B']
APP=P(os.environ.get('LIT_RUNTIME',P.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies'))
def cmd(*args):subprocess.run(args,check=True)
def dependencies():
    pin=js(Q/'runtime/pins.json')
    for k,h in pin.items():
        if sha(RT/k)!=h:raise ValueError('Changed dependency '+k)
    if not (JDK/'bin/javac.exe').is_file():
        with ZipFile(RT/'jdk.zip')as z:z.extractall(RT)
    with ZipFile(RT/'jdk.zip')as z:
        for k in ['bin/javac.exe','bin/java.exe','lib/tools.jar','jre/lib/rt.jar','jre/bin/server/jvm.dll']:
            assert z.read(JDK.name+'/'+k)==(JDK/k).read_bytes(),k
def verify_panel(base,prior):
    verify(base)
    for path in (base,prior):cmd(*PY,L/'verify_run.py',path)
    assert js(prior/'snapshot.json')['base_manifest']==sha(base/'manifest.sha256')
    for f in ['labels.csv','training_blocked.csv','config.json']:assert sha(base/f)==sha(prior/f)
    cfg=js(base/'config.json')
    assert cfg['seeds']==[20261228,20261229,20261230] and cfg['grids']==[100,200,400]
    return cfg
def snapshot(base,prior):
    dirs=['mesh','src','book','pool','original','runtime']
    files=[p for k in dirs for p in (Q/k).iterdir()if p.is_file() and p.suffix in {'.md','.py','.java','.mjs','.gz','.jar','.zip','.txt','.csv','.json','.pom'} and not (k=='original' and p.name in ['audit.json','phases.csv','bytecode.csv','weka.csv'])]
    files+=[Q/'run.py',Q/'README.md',L/'verify_run.py',W/'manifest.json']
    files+=list((L/'src').glob('*.py'))
    files+=[W/k for k in js(W/'manifest.json')]
    return dict(base=str(base),prior=str(prior),base_manifest=sha(base/'manifest.sha256'),prior_manifest=sha(prior/'manifest.sha256'),
        config=js(base/'config.json'),files={p.relative_to(L).as_posix():sha(p)for p in sorted(files)})
def task(out,key,args,office=False):
    env=os.environ.copy()
    if office:env['PYTHONPATH']=''
    path=out/'environment'/(key+'.log')
    print('Running',key,flush=True)
    with path.open('w',encoding='utf8')as f:
        t=time.perf_counter();print(datetime.now().astimezone().isoformat(),list(map(str,args)),file=f,flush=True)
        proc=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,env=env)
        print('Seconds',time.perf_counter()-t,'Exit',proc.returncode,file=f)
    if proc.returncode:raise RuntimeError('See '+str(path))
def plan(base,prior,out):
    b=['--base',base];a=[*b,'--out',out];w=Q/'cache'/out.name
    yield 'original','original/audit.py',[]
    yield 'pool','pool/prepare.py',b+['--out',out/'pool']
    yield 'mesh','mesh/build.py',b+['--out',Q/'cache/mesh']
    for step,script in [('train','fit'),('sensitivity','balanced'),('stress','check_leakage')]:
        yield step,'src/'+script+'.py',a+['--work',w/step]
    yield 'maps','src/maps4.py',a+['--prior',prior]
    yield 'score','src/evaluate4.py',a+['--prior',prior]
def validate(out,prior):
    task(out,'independent',[*PY,Q/'src/verify_metrics.py','--out',out,'--prior',prior])
    assert js(out/'environment/leakage.json')['passed']
    assert read(out/'map_checks.csv').max_native_error.max()<1.e-10
    assert read(out/'environment/exports.csv').export_error.max()<1.e-10
    assert sha(out/'pool/pool.csv')==js(out/'pool/checks.json')['sha256']['pool.csv']
    assert js(out/'environment/fits.json')['classifier_train_hash']==js(out/'balanced/checks.json')['pool_hash']
    a=js(Q/'original/audit.json');assert a['phases']['energy_exact']==22869 and a['jar']['identical']==2864
    for s in ['original','cache/mesh']:
        target=out/'environment'/s.split('/')[-1];target.mkdir(exist_ok=True)
        for p in (Q/s).iterdir():
            if p.suffix in ['.json','.csv'] or p.name=='SHA256SUMS':shutil.copyfile(p,target/p.name)
    assert js(out/'environment/mesh/audit.json')['rows']==read(out/'map_checks.csv').cells.sum()
def compare(out,ref):
    assert sha(out/'labels.csv')==sha(ref/'labels.csv')
    checks={}
    for k in ['pool/pool','features','gfa_seeds','ward_seeds','classifier','training','predictions','by_system','by_series','coverage','summary','paired','ward_paired','panels','sensitivity','area','funnel','convergence','balanced/ward_seeds','balanced/selected','balanced/summary']:
        f=k+'.csv';l=read(out/f,keep_default_na=False);r=read(ref/f,keep_default_na=False)
        pd.testing.assert_frame_equal(l,r,check_exact=True)
        checks[f]=dict(rows=len(l),same_bytes=sha(out/f)==sha(ref/f))
    trees=list((out/'models').glob('*.bin'))
    assert len(trees)>0 and all(sha(f)==sha(ref/'models'/f.name)for f in trees)
    n=0
    for f in (out/'maps').glob('*.npz'):
        if f.name.startswith(('Z23_','M13_')):continue
        with np.load(f)as a,np.load(ref/'maps'/f.name)as r:
            for k in ['D05_Ward','D05_plain','D05_GFA','D05_fixed']:np.testing.assert_array_equal(a[k],r[k])
        n+=1
    print('Repeated',len(checks),'tables,',n,'maps and',len(trees),'models',flush=True)
    dump(out/'environment/repeat.json',dict(reference=str(ref),maps=n,forests=len(trees),tables=checks))
def publish(base,prior,out):
    task(out,'figure',[*PY,Q/'src/figure4.py',out])
    task(out,'word',[APP/'python/python.exe','-B',Q/'src/report4.py',out],True)
    task(out,'book',[APP/'node/bin/node.exe',Q/'book/workbook.mjs',out.resolve()],True)
def finish(base,prior,out):
    assert not (out/'manifest.sha256').exists()
    with ZipFile(out/'GFA_LIT04_report.docx')as doc:
        assert doc.testzip()is None and len(ET.fromstring(doc.read('word/document.xml')).findall('.//{*}hyperlink'))>=2
    with ZipFile(out/'GFA_LIT04_results.xlsx')as wb:
        assert wb.testzip()is None
        tabs=[k for k in wb.namelist()if re.fullmatch('xl/worksheets/sheet[0-9]+.xml',k)]
        assert len(tabs)==14
        formulas=0
        for k in tabs:
            sheet=ET.fromstring(wb.read(k));assert not sheet.findall(".//{*}c[@t='e']")
            formulas+=len(sheet.findall('.//{*}f'))
    dump(out/'environment/office.json',dict(sheets=len(tabs),formulas=formulas,errors=0))
    st=snapshot(base,prior)
    for k,h in st['files'].items():
        path=L/k
        if not k.startswith('fourth/')or path.suffix not in ['.py','.md','.mjs','.java','.json','.gz','.csv']:continue
        dst=out/'code'/path.relative_to(Q);dst.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(path,dst);assert sha(dst)==h
    dump(out/'snapshot.json',st)
    dump(out/'environment/versions.json',dict(python=sys.version,platform=platform.platform(),
        java='Amazon Corretto 8.514.01.1',weka='3.7.13',packages={k:im.version(k)for k in ['numpy','pandas','scipy','joblib','matplotlib']}))
    for f in [Q/'README.md',L/'verify_run.py']:shutil.copyfile(f,out/f.name)
    paths=sorted(f for f in out.rglob('*')if f.is_file())
    with (out/'manifest.sha256').open('x',encoding='utf8',newline='\n')as fp:
        for f in paths:fp.write(sha(f)+'  '+f.relative_to(out).as_posix()+'\n')
    cmd(*PY,L/'verify_run.py',out)
def main():
    if not __debug__:raise RuntimeError('Do not disable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['all','compute','complete','verify','expand'])
    p.add_argument('--base',type=P,default=RUNS/'R9/lit01')
    p.add_argument('--prior',type=P,default=RUNS/'R9/lit03')
    p.add_argument('--id');p.add_argument('--config',type=P);p.add_argument('--compare',type=P)
    a=p.parse_args();base=a.base;prior=a.prior
    if a.action in ('complete','verify')and not a.id:p.error('--id is required')
    tag=a.id or 'lit04_'+datetime.now().strftime('%Y%m%d_%H%M%S')
    assert re.fullmatch('[A-Za-z0-9_-]+',tag)
    if a.action=='expand':
        if not a.config:p.error('Provide the complete expanded configuration via --config')
        panel=js(a.config)['snapshot']
        assert re.fullmatch('[A-Za-z0-9_-]+',panel)
        home=RUNS/panel;base=home/(tag+'_a');second=home/(tag+'_b');prior=home/(tag+'_c')
        assert not any(d.exists()for d in [base,second,prior,home/tag])
        cmd(*PY,L/'run.py','all','--config',a.config,'--id',base.name)
        cmd(*PY,L/'second/run.py','all','--base',base,'--id',second.name)
        cmd(*PY,L/'third/run.py','all','--base',base,'--prior',second,'--id',prior.name)
    c=verify_panel(base,prior)
    assert re.fullmatch('[A-Za-z0-9_-]+',c['snapshot'])
    out=RUNS/c['snapshot']/tag
    print('Output',out,flush=True)
    if a.action=='verify':
        cmd(*PY,L/'verify_run.py',out);assert js(out/'snapshot.json')==snapshot(base,prior);return
    if (out/'manifest.sha256').exists():raise FileExistsError('Closed run')
    dependencies()
    cmd(*PY,W/'run.py','verify')
    if a.action!='complete':
        out.mkdir(parents=True,exist_ok=False);(out/'environment').mkdir()
        st=snapshot(base,prior);dump(out/'snapshot.json',st)
        for key,script,args in plan(base,prior,out):task(out,key,[*PY,Q/script,*args])
    else:
        assert out.is_dir() and sha(out/'labels.csv')==sha(base/'labels.csv')
    validate(out,prior)
    if a.compare:compare(out,a.compare)
    if a.action=='compute':return
    publish(base,prior,out);finish(base,prior,out)
if __name__=='__main__':main()
