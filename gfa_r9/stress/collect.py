"""Rebuild the compact local inputs. Run from GFA_Benchmark."""
import argparse,sys,hashlib,csv,io,json
from collections import defaultdict
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from panels import folds,labels,read,HERE
def sha(data):return hashlib.sha256(data).hexdigest()
def write(file,data,check):
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(data)
    if check:assert file.read_text(encoding='utf8')==f.getvalue(),file
    else:
        file.parent.mkdir(exist_ok=True)
        file.write_bytes(f.getvalue().encode())
def collect(root,lit,work,prepare,check):
    assert __debug__
    o=lit/'runs/R9/lit01'
    archive=Path('round9/w14')
    manifest={path:h for h,path in (line.split('  ',1) for line in (o/'manifest.sha256').read_text().splitlines())}
    snap=json.loads((o/'snapshot.json').read_text(encoding='utf8'))['files']
    assert sha((o/'snapshot.json').read_bytes())==manifest['snapshot.json']
    for n in ['stress_members','stress_folds','stress','stress_raw']:
        path=archive/(n+'.csv')
        assert sha(path.read_bytes())==snap[str(path).replace('/','\\')]
    for name in ['stress_predictions','stress_fits','stress_by_system','sensitivity']:
        file=name+'.csv'
        assert sha((work/'lit01'/file).read_bytes())==manifest[file]==sha((o/file).read_bytes())
    d=labels(root)
    cases=defaultdict(dict)
    for r in read(archive/'stress_members.csv'):
        c,i=r['case'],r['obs_id']
        assert r['system']==d[i]['system'] and r['formula']==d[i]['formula'] and i not in cases[c]
        cases[c][i]=r['status']
    out=HERE/'inputs'
    assert all(set(t)==set(d) and set(t.values())<={'flag','below_minimum','kept'} for t in cases.values())
    write(out/'cases.csv',[dict(case=c,**{s:' '.join(i for i in d if t[i]==s) for s in ('flag','below_minimum')})
                           for c,t in cases.items()],check)
    sets={(c,s):(tr,te) for c,s,tr,te in folds(root)}
    seeds=['20261228','20261229','20261230']
    seen=set()
    for r in read(archive/'stress_folds.csv'):
        c,s,k=r['case'],r['test_system'],r['seed']
        tr,te=sets[c,s]
        assert len(tr)==int(r['n_train']) and len(te)==int(r['n_test'])
        assert sha('\n'.join(tr).encode())==r['train_ID_hash'] and k in seeds and (c,s,k) not in seen
        seen.add((c,s,k))
    assert len(seen)==330 and len(sets)==110 and len({tuple(tr) for tr,te in sets.values()})==76
    if prepare:return
    for f in ('ward.csv','splits.csv'):
        assert (work/'ward1'/f).read_bytes()==(work/'ward2'/f).read_bytes()
    def convert(c):return 'all' if c=='strict' else c
    splits=read(work/'ward1/splits.csv')
    assert len(splits)==111
    for r in splits:
        c,s=convert(r['case']),r['fold']
        if c=='blocked':continue
        assert r['train_ids'].split()==sorted(sets[c,s][0])
    wide={(c,i):dict(case=c,obs_id=i) for (c,s),(tr,te) in sets.items() for i in te}
    for r in read(work/'ward1/ward.csv'):
        c,i=convert(r['case']),r['obs_id']
        if c=='blocked':continue
        assert r['fold']==d[i]['system']
        col='Ward_'+r['seed']
        assert col not in wide[c,i]
        wide[c,i][col]=r['mm']
    logs={}
    for r in read(work/'lit01/stress_fits.csv'):
        c,s,m=r['case'],r['system'],r['model_id']
        tr,te=sets['all' if m=='RF_old' else c,s]
        ids=r['train_ids'].split()
        assert set(ids)<=set(tr) and len(set(ids))==len(ids)==int(r['n_train'])
        assert (sha('\n'.join(ids).encode()) if ids else '')==r['train_ID_hash']
        assert r['test_ids'].split()==sets[c,s][1]
        logs[c,s,m]=r['train_ID_hash']
    assert len(logs)==4840
    fixed={(r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv') if r['variant']=='strict'}
    def same(a,b):return (a==b) or bool(a and b and abs(float(a)-float(b))<1e-12)
    fits=set('RF X20_RF Median DU22_Magpie DU22_CompVec DU22_RP88 DU22_Oliynyk M05_RQGPR M09_RF16 M09_RF16_pruned X21_C X21_R'.split())
    checked=set()
    for r in read(work/'lit01/stress_predictions.csv'):
        c,i,m=r['case'],r['obs_id'],r['model_id']
        assert (c,i,m) not in checked and logs[c,d[i]['system'],m]==r['train_ID_hash']
        checked.add((c,i,m))
        orig=fixed['RF' if m=='RF_old' else m,i]
        if m not in fits or c=='all':assert same(orig['score'],r['score']),(c,i,m,orig['score'],r['score'])
        if c=='all' or m=='RF_old':assert same(orig['pred_mm'],r['pred_mm']),(c,i,m)
        if m=='RF_old':continue
        if m in fits:wide[c,i][m+'_score']=r['score']
        wide[c,i][m+'_mm']=r['pred_mm']
    assert len(checked)==44*len(wide) and all(len(r)==60 for r in wide.values())
    write(out/'refits.csv',list(wide.values()),check)
    print(len(checked),'LIT01 predictions,',3*len(wide),'strict Ward predictions')
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--prepare',action='store_true')
    ap.add_argument('--check',action='store_true')
    collect(**vars(ap.parse_args()))
