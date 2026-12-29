"""Test how much of Ward's feature pipeline is determined before fitting any models."""
from pathlib import Path
from collections import defaultdict
from itertools import product
from zipfile import ZipFile
from io import BytesIO
import csv,json,hashlib
import numpy as np
import pandas as pd
from extract_refs import features,solve
W=Path(__file__).resolve().parent
out=W/'audit'; data=W/'embedded'
mag=next((W/'reference').glob('magpie-02d83afa*.zip'))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(mag)=='fdd9c87778fe73513e6a158e6609451babb06d50244418ff718321dc6eceef00'
with ZipFile(mag)as m,ZipFile(W/'Ward2018.zip')as z:
    prefix=m.namelist()[0].split('/')[0]+'/'
    assert m.testzip()is None
    src='Ward2018/data/magpie/'
    files=[k for k in z.namelist()if k.startswith(src)and not k.endswith('/')]
    assert len(files)==7 and all(z.read(k)==m.read(prefix+k[len(src):])for k in files)
    def table(k):
        return m.read(prefix+'lookup-data/'+k+'.table').decode().splitlines()
    dx=pd.read_csv(BytesIO(z.read('Ward2018/data/dTx/dTx.csv')))
    assert list(dx.columns[:-1])==pd.read_csv(data/'attributes.csv').attribute.tolist()
    u=pd.read_csv(data/'elements.csv',index_col='element',float_precision='round_trip')
    sy=u.index.tolist()
    tab={k:u[k].values for k in u}
    ox={s:tuple(map(int,q.split()))for s,q in zip(sy,table('OxidationStates'))}
    def get_ionic(names,x):
        return int(len(names)>1 and any(abs(x@a)<1e-6 for a in product(*(ox[e]for e in names))))
    ref=pd.read_csv(data/'validation.csv',keep_default_na=False)
    assert ref.csv_row.tolist()==list(range(2,len(dx)+2))
    ival=[get_ionic(*features(f,sy,tab)[1:])for f in ref.formula]
    assert np.array_equal(ival,dx.CanFormIonic)
    matching=[]
    for k in tab:
        values=pd.to_numeric(pd.Series(table(k)),errors='coerce').to_numpy()
        same=np.isclose(values[:112],tab[k],equal_nan=True,rtol=1e-10,atol=1e-12)
        matching.append(dict(property=k,lines=len(values),matches=sum(same),different=' '.join(u.index[~same])))
    pd.DataFrame(matching).to_csv(out/'mirror_vs_ward.csv',index=False)
by=defaultdict(list)
with (data/'phases.csv').open(encoding='utf8',newline='')as fp:
    for row in csv.DictReader(fp):
        names=row['elements'].split('|')
        by[frozenset(names)].append((names,[float(t)for t in row['fractions'].split('|')],float(row['delta_e'])))
path=W.parent/'runs/R9/lit01/labels.csv'
assert sha(path)==json.loads((out/'audit.json').read_text())['labels_sha256']
r9=pd.read_csv(path,encoding='utf-8-sig')
keys=list(dx.columns[:204])
cols=['obs_id','system','formula']
rows=[]
for row in r9.itertuples():
    f,names,x=features(row.formula,sy,tab)
    f[196]=get_ionic(names,x)
    f+=solve(names,x,by)
    assert np.isfinite(f).all()and len(f)==len(keys)
    rows.append([row.obs_id,row.system,row.formula]+f)
pd.DataFrame(rows,columns=cols+keys).to_csv(out/'R9_features_204.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
overlap=pd.read_csv(out/'overlap.csv',keep_default_na=False)
count=overlap[overlap.relation=='exact'].groupby('dataset').R9_obs_id.nunique().to_dict()
info=dict(magpie_zip_sha256=sha(mag),magpie_root_equal=len(files),ionic_dTx_equal=len(ival),
          R9_features=len(keys),R9_rows=len(rows),R9_elements=len(set('-'.join(r9.system).split('-'))),
          missing_attributes=dx.columns[204:-1].tolist(),overlap_unique=count,
          mirror_equal=sum(int(a['matches'])for a in matching),mirror_checked=len(matching)*112)
(out/'coverage.json').write_text(json.dumps(info,indent=2),encoding='utf8')
print(info)
