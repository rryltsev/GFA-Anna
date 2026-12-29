"""Read sealed LIT01-04 checks. Emit identifiers, counts, checksums and diagnostic aggregates only."""
from pathlib import Path
import csv,json,argparse,hashlib,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from audit import check,read,save

def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def main(base,out,downloads,verify):
    lit=base.parents[1]
    stage=['lit01','lit02','lit03','lit04']
    manifests={s:dict(t.split('  ',1)[::-1] for t in (base/s/'manifest.sha256').read_text('utf-8-sig').splitlines()) for s in stage}
    sources={}
    def take(s,path):
        f=base/s/path;h=sha(f)
        check(manifests[s][path]==h,(s,path))
        sources[s,path]=dict(stage=s,table=path,sha256=h)
        return f
    def js(path):return json.loads(path.read_text('utf-8-sig'))
    def table(s,path):return read(take(s,path))
    history=[]
    for s in stage:
        for r in read(take(s,'model_registry.tsv'),'\t'):
            history.append(dict(stage=s,**{k:r[k] for k in ['model_id','implementation','confirmation','independence','points','predictors']}))
    files=[]
    def record(method,kind,path,h,user=True):
        check(sha(path)==h,path.name)
        if downloads and user:check(sha(downloads/path.name)==h,path.name)
        files.append(dict(method=method,kind=kind,bytes=path.stat().st_size,sha256=h))
    papers=lit/'third/papers'
    provider=js(papers/'sources.json')
    for method,name in [('Z22','1-s2.0-S0022309322004422-main.pdf'),('M11','1-s2.0-S0022309326003133-main.pdf'),
                        ('PHS','1-s2.0-S0966979506002937-main.pdf'),('PHSS_Rao','ramakrishnarao2012.pdf'),
                        ('PHSS_Vincent','vincent2012.pdf')]:
        record(method,'paper',papers/name,provider[name]['sha256'])
    ward=lit/'ward2018'
    record('D05','partial_archive',ward/'Ward2018.zip',js(ward/'manifest.json')['Ward2018.zip'])
    wa=js(take('lit04','environment/original/audit.json'))
    for name,tag in [('Magpie.jar','magpie'),('oqmd_hull.txt','oqmd')]:
        record('D05',tag,lit/'fourth/original'/name,wa['sha256'][name])
    access=table('lit03','access.csv')
    record('Z22','supplement',papers/'1-s2.0-S0022309322004422-mmc1.csv',
           next(r['sha256'] for r in access if r['dataset']=='Z22'),False)
    check(len(set(r['sha256'] for r in files))==9,'materials')
    refs=table('lit01','reference_checks.csv')
    check(len(refs)==50,'LIT01 reference count')
    for s in stage[1:]:
        a=table(s,'reference_checks.csv')
        check(len(a)==44,'reference count')
        for x,y in zip(refs,a):
            for k in ('model','system','test','status'):check(x[k]==y[k],k)
            for k in ('observed','expected'):check(abs(float(x[k])-float(y[k]))<1e-12,k)
    more=refs[44:]
    counts=[]
    def result(model_id,what,n,value,unit):
        counts.append(dict(model_id=model_id,check=what,n=n,value=value,unit=unit))
    a=table('lit01','M05_author_check.csv')
    check(len(a)==980,'Zhou')
    cols='MSdc MSdn SDdc SDdn RMS Scorr DcoE MinE'.split()
    result('M05','features_max_abs',len(a)*len(cols),max(abs(float(r[k])) for r in a for k in cols),'absolute')
    result('M05','log_target_max_abs',len(a),max(abs(float(r['lnD_abs_error'])) for r in a),'absolute')
    a=table('lit01','M13_check.csv')
    result('M13','inputs_max_abs_reconstructed',len(a),max(float(r['max_abs_reconstructed']) for r in a),'absolute')
    a=table('lit01','M09_LaAlC.csv')
    result('M09','unique_Al_C_La',len(a),len({r['obs_id'] for r in a}),'points')
    a=table('lit01','m10_checks.csv')
    b=table('lit02','methods/m10/check_dpn.csv')
    for x in a:
        y=next(r for r in b if r['variant']==x['variant'])
        check(x['sha256']==y['sha256'] and float(x['r2_filename'])==float(y['reference']),'weights')
        result('M10',x['variant']+'_R2_replay_difference',int(y['n']),abs(float(x['r2_replay'])-float(y['R2'])),'absolute')
        result('M10',x['variant']+'_map_max_abs',int(x['map_rows']),float(x['map_max_abs_mm']),'mm')
    a=table('lit02','methods/m10/check_rf.csv')
    result('M10','RF_reference_pass',len(a),sum(r['passed']=='True' for r in a),'configurations')
    a=table('lit02','methods/controls/x21_check.csv')
    for m in sorted({r['model_id'] for r in a}):
        b=[r for r in a if r['model_id']==m]
        result(m,'internal_max_abs',sum(int(r['n']) for r in b),max(float(r['max_abs_error']) for r in b),'absolute')
    a=table('lit02','methods/controls/z23_check.csv')
    result('Z23','internal_max_abs',len(a),max(float(r['max_error_replay']) for r in a),'absolute')
    a=table('lit02','methods/d20/fig5.csv')
    result('D20','fig5_max_abs',len(a)*2,max(abs(float(r[k])) for r in a for k in ('delta_a_px','delta_b_px')),'pixels')
    a=table('lit03','methods/m11/author_checks.csv')
    for v in sorted({t['variant'] for t in a}):
        z=[t for t in a if t['variant']==v]
        n=sum(int(t['n']) for t in z)
        result('M11',v+'_pred_match_1e4',n,sum(int(t['pred_n_1e4']) for t in z),'predictions')
        result('M11',v+'_pred_max_abs',n,max(float(t['pred_max']) for t in z),'mm')
    a=table('lit03','methods/history/m11_table2.csv')
    result('M11','table2_match_3digits',len(a),sum(t['same_3digits']=='True' for t in a),'cells')
    a=js(take('lit03','methods/z22/checks.json'))
    result('Z22','internal_finite',a['seed_rows'],a['finite'],'predictions')
    a=table('lit03','methods/physics/table_errors.csv')
    result('PHS_PHSS','source_examples',len(a),sum(int(t['n']) for t in a),'rows')
    a=table('lit03','methods/physics/directional_controls.csv')
    result('PHS_PHSS','matches_integer',len(a),sum(t['matches_integer']=='True' for t in a),'directions')
    result('D05','exact_energy',wa['phases']['matched'],wa['phases']['energy_exact'],'phases')
    result('D05','identical_magpie',2864,wa['jar']['identical'],'entries')
    for name,values in [('history',history),('materials',files),('additional',more),('checks',counts),('sources',list(sources.values()))]:
        save(out/(name+'.csv'),values,verify)
    print('OK |',len(sources),'sealed logs |',len(history),'registry rows |',len(counts),'numerical controls |',len(files),'materials')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base',type=Path,required=True,help='literature_models/runs/R9')
    ap.add_argument('--downloads',type=Path)
    ap.add_argument('--out',type=Path,default=HERE/'inputs')
    ap.add_argument('--check',action='store_true',dest='verify')
    main(**vars(ap.parse_args()))
