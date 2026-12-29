"""Build a conflict-intolerant union of the four sealed literature result sets."""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import argparse, csv, json

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def save(path,rows):
    rows=list(rows)
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def check(ok,reason):
    if not ok:raise ValueError(reason)

def merge(inputs,out):
    data={}
    out.mkdir(exist_ok=True,parents=True)
    sources=defaultdict(list)
    audit=[]
    for name,fields in {'labels':'obs_id','predictions':'variant model_id obs_id','summary':'variant model_id','by_series':'variant model_id series','by_system':'variant model_id system'}.items():
        union={}
        for folder in inputs:
            file=folder/(name+'.csv')
            rows=read(file)
            first=len(union)
            seen=set()
            for r in rows:
                key=tuple(r[f] for f in fields.split())
                check(key not in seen,('duplicate',folder.name,name,key))
                seen.add(key)
                if name=='summary':sources[key].append(folder.name)
                if key in union:check(union[key]==r,('conflict',folder.name,name,key))
                else:
                    check(name!='labels' or folder==inputs[0],('panel changed',key))
                    union[key]=r
            if name=='labels':check(set(union)==seen,'labels')
            audit.append(dict(stage=folder.name,table=name,rows=len(rows),added=len(union)-first,repeated=len(rows)-len(union)+first,
                              input_sha256=sha256(file.read_bytes()).hexdigest()))
        data[name]=union
        if name!='labels':save(out/(name+'.csv'),[union[k] for k in sorted(union)])
    for var,m in sources:
        check({i for v,k,i in data['predictions'] if (v,k)==(var,m)}=={i for i, in data['labels']},(var,m))
    save(out/'inputs.csv',audit)
    save(out/'lineage.csv',(dict(variant=v,model_id=m,stages=' '.join(sources[v,m]),in_lit04='lit04' in sources[v,m]) for v,m in sorted(sources)))
    print({n:len(d) for n,d in data.items()})
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',nargs=4,type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    merge(args.input,args.out)
