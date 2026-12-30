from dataio import *
from predict import COLS
def execute(args,log):
    subprocess.run([sys.executable,'-B',*args],check=True,stdout=log,stderr=subprocess.STDOUT)
def checks(c,out):
    with (out/'verification.log').open('w',encoding='utf8') as log:
        execute(['-m','unittest','discover','-s',L/'tests','-v'],log)
        execute([L/'assets/physical/verify.py',out/'r9_miedema_kim.csv'],log)
        execute([L/'assets/xlit/verify.py','--kit',K],log)
        execute([L/'assets/xlit/m10.py','--out',out],log)
        execute([L/'assets/extra/replay.py','--out',out],log)
    print('Reference checks complete',flush=True)
def m13(c,out):
    with (out/'M13.log').open('w',encoding='utf8')as log:
        execute([L/'assets/extra/refit.py','--data',out,'--out',out,'--snapshot',c['snapshot'],'--maps'],log)
def combine(c,out):
    sys.path.insert(0,str(L/'assets/xlit'))
    import m10
    pr=read(out/'predictions.csv')
    core=pr[pr.variant.isin(['strict','blocked'])&~pr.model_id.str.startswith(('M13_','Z23'))]
    a=read(out/'M13_predictions.csv')
    sys.path.insert(0,str(L/'assets/physical'))
    from verify import kim
    phases=[]
    for row in csv.reader((W/'phase_sites.csv').read_text(encoding='utf-8-sig').splitlines()):
        if row[:3]==['B-Co-W','h15','core']:
            atoms={el:int(n or 1) for el,n in re.findall(r'([A-Z][a-z]?)([0-9]*)',row[3])}
            phases.append([atoms.get(el,0)for el in ('B','Co','W')])
    assert len(phases)==15
    d=read(out/'labels.csv');other=[]
    for s,t in d.groupby('system'):
        X=t[XYZ].values
        for key in ('base','mixup','KIM'):
            if key=='KIM':
                values=kim(X,('B','Co','W'),phases) if s=='B-Co-W' else np.full(len(t),np.nan)
                model='KIM';label='phase_adaptation';why='no_complete_phase_inputs';nh=0;h=''
            else:
                values=m10.predict(tuple(s.split('-')),X,key)
                model='M10_'+key;label='diagnostic';why='missing_element'
                rec=read(out/'m10_checks.csv').set_index('variant').loc[key];nh=rec.train_rows;h=rec.sha256
            for z,v in zip(t.itertuples(),values):
                good=np.isfinite(v)
                other.append((c['snapshot'],'fixed',z.obs_id,s,z.series_id,z.source_group,model,label,'author' if key!='KIM'else 'fixed',v,v,v if key!='KIM'else np.nan,np.nan,'ok' if good else 'missing',''if good else why,h,0,nh,z.panel))
    files=[core,a,pd.DataFrame(other,columns=COLS)]
    if (out/'z23_predictions.csv').exists():files.append(read(out/'z23_predictions.csv'))
    p=pd.concat(files,ignore_index=True)
    assert not p.duplicated(['variant','model_id','obs_id']).any()
    write(out/'predictions.csv',p)
def clean_compare(out,o2):
    log=[]
    for name in ['predictions','seeds','id_crosswalk','extended','summary','by_series','area','M13_predictions','paired','sensitivity','funnel']:
        a=read(out/(name+'.csv'));b=read(o2/(name+'.csv'))
        pd.testing.assert_frame_equal(a,b,check_exact=False,rtol=1e-11,atol=1e-11)
        log.append(dict(file=name,rows=len(a),status='pass',identical_bytes=sha(out/(name+'.csv'))==sha(o2/(name+'.csv'))))
    for path in sorted((out/'maps').glob('*.npz')):
        second=o2/'maps'/path.name
        same=sha(path)==sha(second)
        with np.load(path,allow_pickle=False) as f,np.load(second,allow_pickle=False) as g:
            assert sorted(f.files)==sorted(g.files)
            if not same:
                for k in f.files:np.testing.assert_allclose(f[k],g[k],rtol=1e-10,atol=1e-10,equal_nan=True)
            log.append(dict(file=path.name,rows=len(f[f.files[0]]),status='pass',identical_bytes=same))
    write(out/'clean_replay.csv',log)
