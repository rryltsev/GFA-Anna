"""Local regression test using only the retrospective fixture from extension/replay.py."""
from pathlib import Path
import sys,argparse,shutil,hashlib,os,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
import train

def run(lit,base,work):
    train.check(work.is_relative_to(lit/'overnight'),'private path')
    train.check(json.loads((base/'config.json').read_text('utf-8-sig'))['snapshot']=='R7_FIXTURE_NOT_EVIDENCE','fixture')
    sys.path[:0]=list(map(str,[lit/'src',lit.parent/'local_lib',lit/'packages']))
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
    import extra,numpy as np
    tmp=work/'private_control'
    tmp.mkdir(exist_ok=False,parents=True)
    for name in ('labels.csv','training_blocked.csv'):shutil.copyfile(base/name,tmp/name)
    (tmp/'splits').mkdir()
    for file in (base/'splits').glob('*.csv'):shutil.copyfile(file,tmp/'splits'/file.name)
    lab=train.read(tmp/'labels.csv')
    external=train.read(tmp/'training_blocked.csv')
    systems=sorted({t['system'] for t in lab})
    train.check((len(lab),len(external),len(systems))==(135,26,10),'test sizes')
    rows={t['obs_id']:t for t in lab+external}
    def x(t):return [float(t[k]) for k in ('x1','x2','x3')]
    canonical=[]
    for fold in systems+['blocked']:
        parts=train.read(tmp/'splits'/(fold+'.csv'))
        tr=[rows[t['obs_id']] for t in parts if t['role']=='train']
        te=[rows[t['obs_id']] for t in parts if t['role']=='test']
        train.split_check(tr,te)
        raw=[dict(zip(t['system'].split('-'),x(t))) for t in tr]
        fit=extra.fit(raw,np.array([float(t['low']) for t in tr]),20261228,{})
        for s in sorted({t['system'] for t in te}):
            block=[t for t in te if t['system']==s]
            np.random.default_rng(20261228).shuffle(block)
            # Intentionally reverse the input order. extra.fit must canonicalize it.
            a=fit(tuple(reversed(s.split('-'))),np.array([x(t) for t in block])[:,::-1],only={'M05_RQGPR'})
            for t,p in zip(block,a['M05_RQGPR']):
                canonical.append(dict(fold=fold,obs_id=t['obs_id'],model_id='M05_RQGPR',
                    variant='blocked' if fold=='blocked' else 'strict',train_hash=train.digest(tr),
                    n_train=len(tr),status='ok',pred_mm=float(p)))
    train.table(tmp,'predictions',canonical,False)
    files=sorted(tmp.rglob('*.csv'))
    (tmp/'manifest.sha256').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+
                    f.relative_to(tmp).as_posix()+'\n' for f in files),encoding='utf8')
    train.main(lit,tmp,work/'derived',False)
    result=train.read(work/'derived/comparison.csv')
    train.check(len(result)==20 and all(t['series']==t['systems']=='10' for t in result),'rollup')
    print('OK | technical 135-point replay only, no new evidence')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    for k in ('lit','base','work'):cli.add_argument('--'+k,required=True,type=Path)
    args=cli.parse_args()
    run(args.lit.resolve(),args.base.resolve(),args.work.resolve())
