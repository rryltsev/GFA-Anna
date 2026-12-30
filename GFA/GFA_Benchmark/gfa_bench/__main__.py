"""CLI for the 28 Dec. local snapshot. Nothing is submitted to a remote compute service."""
import argparse,subprocess,sys,os,platform,datetime,importlib.metadata as md
from .data import *
def module(name,*args):subprocess.run([sys.executable,'-B','-m','gfa_bench.'+name,*args],check=True)
def freeze():
    from .ml import foldsets,ids
    from .phys_controls import freeze as freeze_controls
    reg=registration()
    assert sha('inputs/bulk_closed.json')==P('inputs/bulk_closed.sha256').read_text().split()[0]
    for k,h in js('inputs/bulk_closed.json')['registered_sha256'].items():assert sha(k)==h,k
    freeze_controls()
    d=pd.read_parquet('data/analysis.parquet')
    for t in tracks:
        g=d[d.track==t].reset_index(drop=True)
        if g.empty:continue
        target=P('splits/'+t+'.json')
        obj=ids(foldsets(g,t),g)
        if target.exists():assert obj==js(target),target
        else:write(target,obj)
    files=['registration.json','data/rc.csv','data/bulk.csv','inputs/bulk_closed.json','data/analysis.parquet','raw/tak.tsv','raw/glass_ternary_landolt.json.gz','raw/glass_ternary_hipt.json.gz']+['splits/'+t+'.json' for t in tracks]
    state={k:sha(k) for k in files}
    path=P('splits/final_inputs.json')
    if path.exists():assert state==js(path),'input or split has changed'
    else:write(path,state)
    print('Verified registration',sha('registration.json'),'and analytic inputs',sha(path))
def source_index():
    urls={'D01':('raw/glass_ternary_landolt.json.gz','https://ndownloader.figshare.com/files/13314428',7191,'formula phase processing gfa'),
          'D03':('raw/glass_ternary_hipt.json.gz','https://ndownloader.figshare.com/files/13298018',5170,'formula system processing phase gfa'),
          'P02':('raw/tak.tsv','https://raw.githubusercontent.com/hackingmaterials/matminer/main/src/matminer/utils/data_files/MiedemaLiquidDeltaHf.tsv',2628,'elem_A elem_B delta_Hf [kJ/mol]'),
          'P01':('inputs/pilot_properties.json','https://doi.org/10.1016/S1002-0071(12)60080-X',73,'r_pm from frozen input'),
          'Magpie':(str(next(P('raw').glob('matminer*.whl'))),'https://pypi.org/project/matminer/0.10.1/',22,'magpie_elementdata/*.table properties')}
    for url in P('raw/ren/source_urls.txt').read_text().splitlines():
        k='raw/ren/'+url.split('/')[-1]
        if k.endswith('.py'):k+='.txt'
        if P(k).exists():urls['D03/'+P(k).name]=(k,url,len(P(k).read_bytes().splitlines())-1,'Ren scans or metadata')
    rows=[dict(id=k,path=p,final=url,sha256=sha(p),date='2026-12-28 local verification',rows=n,schema=sc,license='third-party rights not inferred; local validation',version='frozen file by digest') for k,(p,url,n,sc) in urls.items()]
    for f in sorted(P('raw/access').glob('*.json')):
        d=js(f);d.pop('entries',None);p=f.with_suffix('.dat')
        if p.exists():
            assert sha(p)==d['sha256']
            d.update(path=p.as_posix(),version=d.get('commit') or d['sha256'])
            if 'csv' in p.name or 'glass.data' in p.name:
                lines=p.read_bytes().splitlines()
                d.update(rows=len(lines)-1,schema=lines[0].decode('utf8',errors='replace')[:600])
            if 'xlsx' in p.name:
                import openpyxl
                with p.open('rb') as buf:
                    w=openpyxl.load_workbook(buf,read_only=True)
                    d.update(schema=str([(s.title,s.max_row,s.max_column) for s in w]))
                    w.close()
        rows.append(d)
    save(rows,'data/local_sources.csv')
def manifest():
    source_index()
    paths=[]
    for p in ['raw','inputs','engine','prior','reference','gfa_bench','data','splits','outputs','figures','logs']:
        paths.extend(f for f in P(p).rglob('*') if f.is_file() and '__pycache__' not in f.parts and f.suffix!='.pyc')
    paths.extend(f for f in P('.').glob('*') if f.is_file() and f.name!='run_manifest.json')
    meta=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,python=sys.version,platform=platform.platform(),
        packages={k:md.version(k) for k in ['numpy','scipy','pandas','scikit-learn','pyarrow','matplotlib','pillow','reportlab','pymupdf','openpyxl','joblib']},
        primary=registration()['protocol']['primary'],pre_registration=sha('registration.json'),validation=js('logs/validation.json'),
        local_inputs_only=True,software='CPU, BLAS/OpenMP=1 per worker. Optional GPU training documented in m08_notes.md.',
        sha256={f.as_posix():sha(f) for f in sorted(set(paths))})
    write('run_manifest.json',meta)
    print(len(meta['sha256']),'file digests recorded')
tracks='meltspin sputter D01_sputter rod D06_proxy M07_proxy D07_proxy D08_proxy D20_proxy D15_proxy D13_proxy M10_proxy'.split()
def main():
    if not __debug__:raise SystemExit('Use Python with assertions enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('action',choices=['ingest','audit','freeze','predict','evaluate','report','test','manifest','replay','controls'])
    ap.add_argument('--manifest',default='inputs/sources.tsv')
    ap.add_argument('--config',default='protocol.json')
    ap.add_argument('--track',choices=['physics','tabular'])
    ap.add_argument('--lang',choices=['ru'],default='ru')
    ap.add_argument('--paired',action='store_true')
    ap.add_argument('--bootstrap',type=int,default=10000)
    opt=ap.parse_args()
    reg={p.replace(chr(92),'/'):v for p,v in registration()['sources'].items()}
    assert sha(opt.config)==reg['protocol.json'] and sha(opt.manifest)==reg['inputs/sources.tsv']
    a=opt.action
    for p in ('logs','data','outputs','figures','splits'):P(p).mkdir(exist_ok=True)
    if a=='ingest':
        if not P('data/bulk_search.jsonl').exists():P('data/bulk_search.jsonl').write_bytes(P('inputs/bulk_search.jsonl').read_bytes())
        for m in ('bulk','bulk_audit','rcoff','laser','reconcile'):module(m)
        source_index();ingest()
    elif a=='replay':
        for args in [['audit.py'],['pilot_rc.py','--csv','data/D13_pilot.csv'],['verify_pilot.py']]:
            subprocess.run([sys.executable,'-B',*args],env={**os.environ,'PYTHONPATH':str(P('local_lib').resolve())+os.pathsep+os.environ.get('PYTHONPATH','')},check=True)
        module('phys_test')
    elif a=='audit':audit()
    elif a=='freeze':freeze()
    elif a=='predict':
        freeze()
        if opt.track=='physics':
            module('predict');module('phys_grid','propose');module('phys_numerics')
        elif opt.track=='tabular':
            module('ml',*tracks);module('ward');module('transfer');module('bulk_thermal');module('phys_mlgrid')
        else:ap.error('--track required')
    elif a=='controls':
        for op in ('freeze','permute','sensitivity','summarize'):module('phys_controls',op)
    elif a=='evaluate':
        from .metrics import evaluate
        from .checks import others,labels
        freeze();module('phys_grid','evaluate');evaluate(opt.bootstrap);labels();others();module('external')
    elif a=='test':
        from .checks import tests
        module('phys_test');tests();print(js('logs/validation.json'))
    elif a=='report':
        module('figures');module('report');manifest()
    elif a=='manifest':manifest()
if __name__=='__main__':main()
