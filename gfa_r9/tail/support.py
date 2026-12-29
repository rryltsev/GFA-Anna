"""Training support for the two Ward diameter protocols. Needs the full project."""
import argparse,csv
from pathlib import Path
from statistics import median
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as s:return list(csv.DictReader(s))

def run(folder,out):
    panel=rows(folder/'labels.csv')
    blocked=rows(folder/'training_blocked.csv')
    values={r['obs_id']:r for r in panel+blocked}
    assert len(values)==len(panel)+len(blocked)
    train=[r for r in rows(folder/'training_index.csv') if r['model_id']=='D05_Ward']
    result=[]
    for r in train:
        k=r['fold']
        roles=rows(folder/'splits'/(k+'.csv'))
        a=set(r['train_ids'].split())
        b=set(r['test_ids'].split())
        assert a=={q['obs_id'] for q in roles if q['role']=='train'}
        assert b=={q['obs_id'] for q in roles if q['role']=='test'}
        assert not a&b
        for col in ['system','source_group','key']:
            assert not {values[i][col] for i in a}&{values[i][col] for i in b}
        high=[values[i] for i in a if float(values[i]['low'])>=5]
        d=[float(values[i]['low']) for i in a]
        e=[float(values[i]['low']) for i in b]
        result.append(dict(variant=r['variant'],fold=k,n_train=len(a),n_test=len(b),min_train=min(d),
                           median_train=median(d),max_train=max(d),high_train=len(high),
                           high_train_systems=' '.join(sorted(set(i['system'] for i in high))),
                           max_test=max(e),high_test=sum(t>=5 for t in e),
                           test_above_train=sum(t>max(d) for t in e)))
    out.parent.mkdir(exist_ok=True,parents=True)
    with out.open('w',encoding='utf8',newline='') as s:
        w=csv.DictWriter(s,result[0],lineterminator='\n')
        w.writeheader()
        w.writerows(sorted(result,key=lambda r:(r['variant'],r['fold'])))
    print('OK, disjoint Ward diameter folds:',len(result))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    o=p.parse_args()
    run(o.input,o.out)
