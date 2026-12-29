"""Re-run the numerical archive checks in the Ward research directory only."""
from pathlib import Path
import os,sys,json,hashlib,subprocess
W=Path(__file__).resolve().parent
ROOT=W.parents[1]
os.chdir(ROOT)
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
sys.path.insert(0,str(ROOT/'local_lib'))
os.environ['PYTHONPATH']=os.pathsep.join(map(str,[ROOT/'local_lib',W.parent/'packages',ROOT]))
import numpy as np,pandas as pd
def check(f):
    return json.loads((W/f).read_text(encoding='utf8'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb')as fp:
        for x in iter(lambda:fp.read(1048576),b''):h.update(x)
    return h.hexdigest()
def manifest():
    return {p.relative_to(W).as_posix():sha(p)for p in sorted(W.rglob('*'))if p.is_file() and '__pycache__'not in p.parts and p!=W/'manifest.json'}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    if sys.argv[1:]==['verify']:
        for f,h in check('manifest.json').items():
            assert sha(W/f)==h,f
        print('All listed files verified.');sys.exit(0)
    if sys.argv[1:]:raise SystemExit('Expected no arguments or verify')
    assert sha(W/'Ward2018.zip')=='bcd1d73cc4c771340d0f730b13e413743a6ae129691bdc3fa2c48d7b04aa7299'
    assert sha(next((W/'reference').glob('magpie-02d83afa*.zip')))=='fdd9c87778fe73513e6a158e6609451babb06d50244418ff718321dc6eceef00'
    for s in ['audit_ward.py','extract_refs.py','coverage.py','packing.py','search/check_search.py']:
        print('Checking',s,flush=True)
        subprocess.run([sys.executable,'-B',W/s],check=True)
    a=check('audit/audit.json');refs=check('embedded/audit.json');c=check('audit/coverage.json');p=check('audit/packing.json');s=check('search/audit.json')
    assert a['files']==57 and a['sha256']==refs['archive_sha256']==s['archive_sha256']
    assert c['magpie_root_equal']==7 and c['mirror_equal']==c['mirror_checked']==3472
    assert refs['phases']==22869 and refs['matched']==refs['GCLP_equal_1e_7']==621
    assert refs['max_other_191']<1e-8 and p['checked']==p['equal']==c['ionic_dTx_equal']==621
    assert c['overlap_unique']=={'Dmax':1,'bmg':30,'dTx':1,'gfa':30}
    labels=pd.read_csv(W.parent/'runs/R9/lit01/labels.csv',encoding='utf-8-sig')
    tab=pd.read_csv(W/'audit/R9_features_209.csv',encoding='utf-8-sig')
    assert len(tab)==len(labels)==120 and tab.obs_id.equals(labels.obs_id)
    assert not tab.obs_id.duplicated().any()and np.isfinite(tab.iloc[:,3:].to_numpy()).all()
    assert tab.columns[3:].tolist()+p['missing']==pd.read_csv(W/'embedded/attributes.csv').attribute.tolist()
    assert s['unique_rows']=={'LM601':2711547,'LM105':181401}
    summary=dict(archive_files=a['files'],raw_rows=a['raw_rows'],phases=refs['phases'],R9_points=len(tab),
        Dmax_input_columns=213,calculated_columns=len(tab.columns)-3,still_need_classifier=p['missing'],
        reference_rows=621,matching_keys=7,independently_checked_columns=202,
        archive_overlap=c['overlap_unique'],Dmax_trained=False,R9_predictions=False)
    (W/'audit/summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    (W/'manifest.json').write_text(json.dumps(manifest(),indent=2),encoding='utf8')
    print('WARD PASS',summary)
