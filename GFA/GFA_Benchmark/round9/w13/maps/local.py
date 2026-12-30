"""Offline tables, local URL and hash provenance, atomic fractions."""
from pathlib import Path
import csv, json, hashlib, re, math, io
from functools import lru_cache
from collections import defaultdict
import numpy as np
D=Path(__file__).resolve().parent
def txt(path):
    return (D/path).read_text(encoding='utf-8-sig')
def data(path):
    return json.loads(txt(path))
def read(path,sep=','):
    return list(csv.DictReader((q for q in txt(path).splitlines() if not q.startswith('#')),delimiter=sep))
def save(path,names,rows):
    with (D/path).open('w',encoding='utf-8-sig',newline='') as fh:
        w=csv.writer(fh)
        if isinstance(names,str):names=names.split()
        w.writerow(names)
        for r in rows:
            assert len(r)==len(names),(names,r)
            w.writerow(r)
@lru_cache(None)
def sha(path):return hashlib.sha256((D/path).read_bytes()).hexdigest()
raw=[json.loads(q) for q in txt("download.jsonl").splitlines() if q.strip()]
src={q['path']:q for q in raw if q.get('sha256')}
def url(path,page=None):
    r=src[path]
    assert sha(path)==r['sha256']
    return r['url']+(('#page='+str(page)) if page else '')
def abstract(key):
    root=data(key+'_o.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']
    return root.get('description',{}).get('$','')
def cr(key):
    return data(key+'_c.json')['message']
def doi(key):
    return cr(key)['DOI']
def form(f):
    core=re.sub(r'[\s-]','',f)
    items=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)?',core)
    assert ''.join(a+b for a,b in items)==core,f
    ans={k:float(n or 1) for k,n in items}
    assert len(ans)==len(items),f
    return ans
def frac(f,system):
    raw=form(f)
    keys=system.split('-')
    assert set(raw)<=set(keys),f
    v=np.array([raw.get(k,0) for k in keys])
    return v/v.sum()
