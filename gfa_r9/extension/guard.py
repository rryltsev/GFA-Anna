"""Guard the cumulative LIT input without editing the archived R9 pipeline."""
import csv,json,re,sys,os,argparse
from pathlib import Path
from urllib.parse import unquote
from datetime import datetime

class Invalid(ValueError):pass

def check(ok,what):
    if not ok:raise Invalid(what)

def raw_id(value):
    check(isinstance(value,str),'missing_source')
    x=value.strip().lower()
    check(x not in ('','unknown','nan','none','n/a','null','-'),'missing_source')
    return x

def norm(value):
    key=unquote(raw_id(value)).strip()
    key=re.sub(r'^doi\s*:\s*','',key)
    key=re.sub(r'^(?:https?://)?(?:dx\.)?doi\.org/','',key)
    check(not re.match(r'^10\.\d+/',key) or not re.search(r'\s',key),'invalid_doi')
    return raw_id(key)

def grouped_config(cfg,origins):
    # Flatten explicit transitive aliases for the single-pass replacement in LIT01.
    edges={};spellings=set(origins)
    for a,b in cfg.get('source_aliases',{}).items():
        spellings.update([a,b]);left,right=norm(a),norm(b)
        if left==right:continue
        check(left not in edges or edges[left]==right,'conflicting_alias')
        edges[left]=right
    def endpoint(v):
        seen=set();v=norm(v)
        while v in edges:
            check(v not in seen,'alias_cycle')
            seen.add(v);v=edges[v]
        return v
    spellings.update(cfg.get('exclude_sources',[]))
    keys={f(s) for s in spellings for f in (raw_id,norm)}
    out=cfg.copy()
    out['source_aliases']={k:endpoint(k) for k in sorted(keys) if endpoint(k)!=k}
    out['exclude_sources']=sorted({endpoint(v) for v in cfg.get('exclude_sources',[])})
    return out

def dated(s):
    for fmt in ('%Y-%m-%d','%d.%m.%Y','%Y/%m/%d'):
        try:return datetime.strptime(s,fmt).date()
        except ValueError:pass
    try:return datetime.fromisoformat(s).date()
    except ValueError:raise Invalid('first_seen') from None

def row_check(rows):
    check(bool(rows),'empty_input')
    ids=set()
    for r in rows:
        check(None not in r,'columns')
        for col in ('obs_id','series_id','location','method','first_seen','formula','originating_doi'):
            v=r.get(col)
            check(isinstance(v,str) and v.strip().lower() not in ('','nan','none','unknown','null','n/a','-'),col)
        check(r['obs_id']==r['obs_id'].strip() and not re.search(r'\s',r['obs_id']),'obs_id_spacing')
        check(r['obs_id'] not in ids,'obs_id_collision')
        ids.add(r['obs_id'])
        check(r['method']==r['method'].strip(),'method_spacing')
        norm(r['originating_doi'])
        dated(r['first_seen'].strip())
        for col in ('open_low','open_high'):
            check(str(r.get(col,'')).strip().lower() in ('0','0.0','false'),'open_bounds')

def check_promotions(new,external):
    original={r['obs_id']:r for r in external}
    for r in new:
        old=original.get(r['obs_id'])
        if old is None:continue
        check(all(r[k]==old[k] for k in ('system','key','method','source_group','low','high')),'external_id_collision')

def bootstrap(lit):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    lit=lit.resolve()
    check((lit/'src/dataio.py').is_file(),'literature_models')
    os.chdir(lit.parent)
    dirs=['fourth/src','fourth/mesh','ward2018','third/src','third/physics','second/src','../local_lib','packages','src','..']
    paths=[str((lit/d).resolve()) for d in dirs]
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
    os.environ.update(PYTHONPATH=os.pathsep.join(paths),PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1')
    sys.path[:0]=paths
    import fit
    check(fit.L.resolve()==lit,'wrong_project')
    return fit

def validate(fit,cfg):
    check(bool(re.fullmatch('[A-Za-z0-9_-]+',cfg['snapshot'])) and cfg['snapshot'].upper()!='R9','snapshot')
    check(cfg['seeds']==[20261228,20261229,20261230] and cfg['grids']==[100,200,400],'settings')
    with open(cfg['new_csv'],encoding='utf-8-sig',newline='') as f:
        tab=csv.DictReader(f)
        check(tab.fieldnames and len(set(tab.fieldnames))==len(tab.fieldnames),'columns')
        required={'obs_id','system','series_id','originating_doi','method','formula','low','high','geometry',
                  'units','location','first_seen','accepted','fully_amorphous','critical_verified'}
        check(required.issubset(tab.fieldnames),'columns')
        rows=list(tab)
    row_check(rows)
    _,old,ext=fit.load(fit.js(fit.L/'config.json'))
    origins=list(old.originating_doi)+list(ext.originating_doi)+[r['originating_doi'] for r in rows]
    checked=grouped_config(cfg,origins)
    _,d,b=fit.load(checked)
    ext=ext.copy()
    ext['source_group']=ext.originating_doi.str.strip().str.lower().replace(checked['source_aliases'])
    check_promotions(d.to_dict('records'),ext.to_dict('records'))
    splits=list(fit.folds(d,b,checked))
    for name,tr,te in splits:
        check(len(tr)>0 and len(te)>0,'empty_fold')
        for field in ('obs_id','key','source_group'):
            check(set(tr[field]).isdisjoint(te[field]),field)
        for system in te.system.unique():
            check(not any(set(system.split('-'))<=set(s.split('-')) for s in tr.system.unique()),'superset')
    allrows=fit.pd.concat([d,b],ignore_index=True)
    check(allrows.obs_id.is_unique,'joint_ids')
    elements=sorted({e for s in allrows.system.unique() for e in s.split('-')})
    for e in elements:
        if e not in fit.mesh.ELEMENTS.index:raise Invalid('Ward element '+e)
        props=fit.mesh.ELEMENTS.loc[e]
        missing=list(props.index[~fit.np.isfinite(props)])
        if missing:raise Invalid('Ward properties '+e+' '+','.join(missing))
    x=fit.diamfeatures(allrows)
    check(x.shape==(len(allrows),209) and fit.np.isfinite(x.values).all(),'Ward features')
    return checked,d,b,splits

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--config',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--expand',metavar='NEW_RUN_ID')
    a=ap.parse_args()
    path=a.config.resolve();out=a.out.resolve()
    fit=bootstrap(a.lit)
    cfg=fit.js(path)
    h=fit.sha(cfg['new_csv'])
    normalized,d,b,splits=validate(fit,cfg)
    check(fit.sha(cfg['new_csv'])==h,'input_changed')
    if a.expand:
        check(cfg['snapshot']!='R7_FIXTURE_NOT_EVIDENCE' and cfg.get('status')!='retrospective_test_only'
              and not d.location.astype(str).str.startswith('TEST_ONLY_R7_').any(),'test_only')
        check(re.fullmatch('[A-Za-z0-9_-]+',a.expand),'run_id')
        check(not any((fit.L/'runs'/cfg['snapshot']/(a.expand+end)).exists() for end in ('','_a','_b','_c')),'run_exists')
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf-8') as f:json.dump(normalized,f,ensure_ascii=False,indent=2)
    print('OK |',len(d),'points |',len(splits)-1,'systems |',len(splits[-1][1]),'blocked train | CSV',h,flush=True)
    if a.expand:
        fit.subprocess.run([sys.executable,'-B',fit.Q/'run.py','expand','--config',out,'--id',a.expand],check=True)

if __name__=='__main__':main()
