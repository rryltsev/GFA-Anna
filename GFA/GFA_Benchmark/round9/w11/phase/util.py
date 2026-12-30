"""Offline handling of public research material."""
from pathlib import Path
import re, csv, hashlib, json
import numpy as np
from functools import lru_cache

d=Path(__file__).resolve().parent
def read(path,sep=','):
    with (d/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def save(path,cols,rows):
    with (d/path).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        if type(cols)==str:cols=cols.split()
        w.writerow(cols)
        for row in rows:
            assert len(row)==len(cols),(cols,row)
            w.writerow(row)
def data(name):return json.loads((d/name).read_text(encoding='utf-8-sig'))
@lru_cache(None)
def sha(name):return hashlib.sha256((d/name).read_bytes()).hexdigest()
def logs():
    return {l['path']:l for l in (json.loads(s) for s in (d/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()) if l.get('sha256')}
def url(name,page=None):
    r=logs()[name]
    assert r['sha256']==sha(name)
    return r['url']+(f'#page={page}' if page else '')
def frac(formula,system):
    pat=r'([A-Z][a-z]?)([0-9]+(?:[.][0-9]+)?)?'
    terms=re.findall(pat,formula)
    assert ''.join(e+n for e,n in terms)==formula
    z={e:float(n or 1) for e,n in terms}
    assert len(terms)==len(z) and set(z)<=set(system.split('-')),formula
    p=np.array([z.get(k,0.) for k in system.split('-')])
    return p/p.sum()
