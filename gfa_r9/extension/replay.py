"""Technical regression only. Previously seen R7 data, no promotion into published R9."""
from pathlib import Path
import sys,shutil,argparse,subprocess
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from guard import bootstrap,check,validate

def fixture(fit,scratch):
    scratch.mkdir(exist_ok=False,parents=True)
    cfg=fit.js(fit.L/'config.json')
    _,d,b=fit.load(cfg)
    x=b[b.system=='B-Co-Mo'].copy()
    check((len(x),len(d),len(b))==(15,120,41),'sizes')
    # Dummy flags and a test date, never exported as measurements.
    x['first_seen']='2000-01-01'
    for col in ('accepted','fully_amorphous','critical_verified','rounding_verified'):x[col]=1
    x['location']='TEST_ONLY_R7_'+x.location.astype(str)
    cols=list(fit.read(fit.L/'new_data_template.csv'))
    x=x[cols].copy()
    new=scratch/'TEST_ONLY_R7.csv'
    fit.write(new,x)
    cfg.update(snapshot='R7_FIXTURE_NOT_EVIDENCE',new_csv=str(new),status='retrospective_test_only')
    fit.dump(scratch/'test_config.json',cfg)
    return cfg,x

def replay(lit,scratch,reference):
    scratch=scratch.resolve();reference=reference.resolve()
    fit=bootstrap(lit)
    import check_leakage
    from metrics import by_series,summary
    cfg,x=fixture(fit,scratch)
    checked,d,b,splits=validate(fit,cfg)
    check((len(d),len(b),len(splits))==(135,26,11),'panel')
    check(set(x.obs_id)==set(d.loc[d.panel=='Rnew','obs_id']),'fixture ids')
    base=scratch/'base';out=scratch/'out'
    base.mkdir();out.mkdir()
    fit.dump(base/'config.json',checked)
    fit.write(base/'labels.csv',d);fit.write(base/'training_blocked.csv',b)
    list(fit.folds(d,b,checked,base))
    q=fit.Q
    subprocess.run([sys.executable,'-B',q/'pool/prepare.py','--base',base,'--out',out/'pool'],check=True)
    # Keep Java classes, work and home private to this test.
    fit.Q=scratch/'build'
    (fit.Q/'src').mkdir(parents=True)
    shutil.copyfile(q/'src/Forests.java',fit.Q/'src/Forests.java')
    fit.run(base,out,scratch/'train')
    check_leakage.run(base,out,scratch/'perturb')
    z=fit.read(out/'ward_seeds.csv')
    keys=['variant','fold','model_id','seed','obs_id']
    def values(a):
        check(not a.duplicated(keys).any() and len(a)==2700,'alignment')
        return a.set_index(keys).sort_index()[['score','train_hash','n_train']]
    fit.pd.testing.assert_frame_equal(values(z),values(fit.read(reference/'ward_seeds.csv')),check_exact=True)
    binaries=sorted((out/'models').glob('*.bin'))
    check(len(binaries)==81 and all(fit.sha(f)==fit.sha(reference/'models'/f.name) for f in binaries),'models')
    check(fit.sha(out/'pool/pool.csv')==fit.sha(reference/'pool/pool.csv'),'external pool')
    p=z.groupby(['obs_id','series','system','source_group','panel','model_id','variant'],as_index=False).score.mean()
    p['pred_mm']=p.score.where(p.model_id!=fit.GFA)
    ss=summary(by_series(p,d.set_index('obs_id'),checked))
    check(len(ss)==8 and ss.full.all() and ss.points.eq(135).all() and ss.systems.eq(10).all(),'coverage')
    fit.write(scratch/'NOT_EVIDENCE.csv',ss)
    checks=fit.read(out/'environment/leakage.csv')
    stats=[]
    for name,u,t in splits:
        leak=checks[checks.fold==name].iloc[0]
        check(leak.identical_forest and leak.max_abs==0 and leak.labels_changed==len(t),name)
        stats.append(dict(fold=name,train=len(u),test=len(t),train_sources=u.source_group.nunique(),
                          test_sources=t.source_group.nunique(),shared_sources=len(set(u.source_group)&set(t.source_group)),
                          shared_keys=len(set(u.key)&set(t.key)),shared_ids=len(set(u.obs_id)&set(t.obs_id)),
                          perturbed=int(leak.labels_changed),max_score_change=float(leak.max_abs),
                          identical_forest=bool(leak.identical_forest),blocked_probes=int(leak.probes_rejected)))
    fit.write(scratch/'folds.csv',stats)
    fits=fit.js(out/'environment/fits.json')
    info=dict(technical_only=True,n_test=len(d),external=len(b),sets=len(ss),rows=len(p),individual=len(z),
              identical_models=len(binaries),gfa_rows=fits['classifier_rows'],gfa_sha256=fits['classifier_train_hash'],
              features=209,**fit.js(out/'environment/leakage.json'))
    fit.dump(scratch/'report.json',info)
    print('OK',info)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--scratch',type=Path,required=True)
    ap.add_argument('--reference',type=Path,required=True,help='Output of the previous local size test')
    replay(**vars(ap.parse_args()))
