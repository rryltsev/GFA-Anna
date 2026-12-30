"""Общие форматы эксперимента. Все файлы рядом со скриптом."""
import os
for var in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS",
            "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","ARROW_NUM_THREADS"):
    os.environ[var]="1"
from pathlib import Path
import json
from hashlib import sha256
import numpy as np
import pandas as pd
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

BASE=Path(__file__).resolve().parent
XYZ=['a','b','c']
ZR=['Ni','Co','Cu']
ELEMENTS={s:('Zr',s,'Al') for s in ZR}
ELEMENTS['Mg']=('Mg','Cu','Gd')
MG_DOI='10.1016/j.msea.2006.02.429'
RUNS={'base':('Gabski',100,False),'fine':('Gabski',200,False),
      'takeuchi':('Takeuchi',100,False),'strict':('Gabski',100,True)}
def digest(path):
    return sha256((BASE/path).read_bytes()).hexdigest()
def write_json(name,obj):
    (BASE/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True)+'\n',encoding='utf8',newline='\n')
def read_json(name):
    return json.loads((BASE/name).read_text(encoding='utf8'))
def save(name,frame):
    pd.DataFrame(frame).to_csv(BASE/name,index=False,encoding='utf-8-sig',lineterminator='\n',float_format='%.15g')
def read(name):
    return pd.read_csv(BASE/name,encoding='utf-8-sig',float_precision='round_trip')
def xy(z):
    return dict(zip(XYZ,z))
def dist(x,y):
    return np.abs(np.asarray(x)-np.asarray(y)).sum(axis=-1)*.5
def tied(x,y):
    return np.abs(np.asarray(x)-y)<=1e-10*np.maximum(1,np.abs(y))
def opt(values):
    return np.flatnonzero(tied(values,np.min(values)))
def list_at(v):
    return '/'.join(f'{z:.10g}' for z in v)
def mdf_series(raw):
    from forest import parse
    f=raw[raw.Reference.str.strip().str.lower()==MG_DOI].copy()
    el=ELEMENTS['Mg']
    f=f[f.Composition.map(lambda t:set(parse(t))==set(el))]
    assert len(f)==11 and f.Composition.is_unique
    out=[]
    for i,r in f.iterrows():
        s=r.Composition
        x=np.round([100*parse(s)[a] for a in el],8)
        assert abs(sum(x)-100)<1e-7 and min(x)>0
        out.append(dict(system='Mg',id=f'Mg{i}',**xy(x),series='Soubeyroux2006',formula=s))
    g=pd.DataFrame(out)
    assert not g.duplicated(XYZ).any()
    return g
