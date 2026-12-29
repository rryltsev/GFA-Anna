"""Strict R9 feature ablations on the 13 unmodified historical masks, using only the public design."""
import argparse,sys,csv,io
from collections import defaultdict,Counter
from pathlib import Path
from statistics import fmean
from time import perf_counter

HERE=Path(__file__).resolve().parent

def run(root,jobs,out,check):
    if not __debug__:raise RuntimeError('Enable assertions')
    root=root.resolve()
    sys.path[:0]=[str(root),str(root/'stress')]
    from h_feature.train import matrices,train,BASE,NEW,MODELS,Parallel,delayed,np
    from panels import folds,read
    start=perf_counter()
    data=read(root/'results/labels.csv')
    index={r['obs_id']:i for i,r in enumerate(data)}
    mats=matrices(read(root/'h_feature/design.csv'),data)
    tested=defaultdict(set)
    mapping={}
    for c,s,tr,te in folds(root):
        key=tuple(index[i] for i in tr)
        assert tuple(sorted(key))==key
        tested[key].update(index[i] for i in te)
        for i in te:mapping[c,i]=key
    assert len(tested)==76 and len(mapping)==1412
    splits=[]
    for j,(key,te) in enumerate(tested.items()):
        tr=list(key)
        for k in ('system','key','obs_id','source_group','series_id'):
            assert not {data[i][k] for i in tr}&{data[i][k] for i in te}
        assert len({data[i]['system'] for i in tr})==len({data[i]['series_id'] for i in tr})
        def sample(rows):
            y=np.log10([float(rows[i]['low']) for i in tr])
            n=Counter(rows[i]['series_id'] for i in tr)
            w=np.array([1/n[rows[i]['series_id']] for i in tr])
            return y,w/w.mean()
        y,w=sample(data)
        alt=sample([dict(r,low='masked',high='masked') if i in te else r for i,r in enumerate(data)])
        for a,b in zip((y,w),alt):np.testing.assert_array_equal(a,b)
        splits.append((j,'strict',tr,sorted(te),y,w))
    references={(int(r['seed']),r['obs_id']):[float(r[m]) for m in MODELS] for r in read(root/'h_feature/strict.csv')}
    assert len(references)==3960
    scores={}
    with Parallel(n_jobs=jobs,batch_size=1) as pool:
        for offset in range(0,len(splits),8):
            batch=splits[offset:offset+8]
            results=pool(delayed(train)(k,batch,mats) for k in BASE+NEW)
            for records in results:
                for j,k,i,*v in records:
                    tr=tuple(splits[j][2])
                    assert (tr,k,i) not in scores
                    scores[tr,k,i]=v
                    obs=data[i]['obs_id']
                    if tr==mapping['all',obs]:
                        np.testing.assert_array_equal(v,references[k,obs])
            print(offset+len(batch),'of',len(splits),'elapsed',round(perf_counter()-start,1),flush=True)
    assert len(scores)==33*sum(map(len,tested.values()))
    f=io.StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['case','obs_id','group',*MODELS])
    for (c,obs),tr in mapping.items():
        i=index[obs]
        for j in range(11):
            start=3*j
            states=(BASE+NEW)[start:start+3]
            pred=[10**fmean(v) for v in zip(*(scores[tr,k,i] for k in states))]
            w.writerow([c,obs,'original' if not j else f'T{j:02d}',*[format(v,'.17g') for v in pred]])
    if check:assert out.read_text(encoding='utf8')==f.getvalue()
    else:
        if out.exists():raise FileExistsError(out)
        out.write_bytes(f.getvalue().encode())
    print('OK',len(splits)*33*len(MODELS),'forests,',len(references)*len(MODELS),'references')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'predictions.csv')
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--check',action='store_true')
    run(**vars(ap.parse_args()))
