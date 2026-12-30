"""Identify ternaries with no Dmax in the ACS supplement. No imputations or training."""
from pathlib import Path
from collections import defaultdict,Counter
import csv, re, json,hashlib,zipfile,io,openpyxl
import pandas as pd
from gfa_bench.data import parse,normalize
P=Path('round9/w02/acs');src=Path('round9/catalog/ci4c00873_si_002.xlsx')
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
assert sha(src)==json.loads(Path('round9/wave01.json').read_text(encoding='utf8'))['sha256'][src.as_posix()]
tabs=pd.read_excel(src,sheet_name=['Dmax','GFA'])
g=tabs['GFA'];d=tabs['Dmax'];name='Alloy Formula'
assert g[name].is_unique and d[name].is_unique and set(d[name])<=set(g[name])
a=g[g['Phase Formation'].eq('BMG')&~g[name].isin(d[name])].copy()
assert len(a)==537 and g['Phase Formation'].eq('BMG').sum()==1211
def terms(s):
    """Group multipliers represent total at.% of that group in the parent."""
    t=''.join(s.split()).replace('[','(').replace(']',')')
    while '(' in t:
        group=re.search(r'\(([^()]+)\)([0-9.]+)',t)
        assert group,s
        q=parse(group.group(1));w=float(group.group(2))/sum(q.values())
        # Repeated elements outside the group are summed in the last parse.
        t=t[:group.start()]+''.join(e+format(v*w,'.10f') for e,v in q.items())+t[group.end():]
    return {k:v for k,v in parse(t).items() if v>0}
def key(vals):return tuple((k,round(v,8)) for k,v in normalize(vals).items())
def inputs(n):
    with open(n,encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
old=inputs('data/bulk.csv')
index=defaultdict(list)
for row in old:
    try:
        if row['composition']:comp=json.loads(row['composition'])
        else:comp=terms(row['formula'])
        index[key(comp)].append(row)
    except (ValueError,AssertionError):pass
paper=inputs('round7/observations.csv')
before={q['formula']:q['Dmm'] for q in paper}
systems={x['system'] for x in inputs('round8/observations.csv')}
excluded=set(Path('round8/mining/excluded.txt').read_text(encoding='utf8').splitlines())
prev8=set(pd.read_csv('round8/Резерв.csv',sep=';')['Состав, ат.%'])
out=[];sizes=Counter()
for n,s in a[name].items():
    vals=terms(s);system='-'.join(sorted(vals))
    sizes[len(vals)]+=1
    if len(vals)!=3:continue
    assert set(vals)==set(re.findall(r'[A-Z][a-z]?',s))
    try:ids=key(vals);ok=True
    except ValueError:ids=();ok=False
    earlier=index.get(ids,[])
    prior=list(dict.fromkeys(r['source']+':'+str(r['source_row'])+' '+str(r['class_raw']) for r in earlier))
    if system in excluded:status='blocked'
    elif s in before:status='already_in_R7'
    elif s in prev8:status='already_in_reserve'
    elif system in systems:status='retained_elsewhere'
    else:status='needs_primary'
    out.append([n+2,s,system,sum(vals.values()),ok,json.dumps(vals),status,before.get(s,''),' | '.join(prior)])
b=pd.DataFrame(out,columns='line formula system sum_raw valid_sum at_percent status R7_Dmm references'.split())
print(sizes);print(b.groupby('status').size())
print(b[b.status.isin(['needs_primary','retained_elsewhere','already_in_reserve'])][['line','formula','references']].to_string(index=False))
print('sum flags',b[~b.valid_sum].formula.tolist())
print('matches',b.references.ne('').sum(),(b.references.str.contains('D12W')).sum())
c=b[b.status!='blocked']
assert not (c.groupby('system').size().drop(index=list(systems),errors='ignore')>=5).any()
b.to_csv(P/'ternaries.csv',encoding='utf-8-sig',index=False)
c.groupby(['system','status']).size().rename('n').reset_index().to_csv(P/'summary.csv',index=False)
print('unique after',len(c),c.system.nunique())
assert len(c)==41 and c.system.nunique()==12
assert len(b[b.status=='needs_primary'].system.unique())==8
assert b.valid_sum.all() and abs(b.sum_raw-100).max()<1.e-5
assert b.loc[b.status=='already_in_R7','R7_Dmm'].str.startswith('>=').sum()==1
target={}
for r in b.loc[b.status=='needs_primary'].itertuples():
    for pos in re.findall(r'D12W:(\d+)',r.references):target[int(pos)]=r
archive=Path('raw/rcoff/D12.zip')
with zipfile.ZipFile(archive) as z:
    data=z.read('datasets/BMG_master - V2.xlsx')
wb=openpyxl.load_workbook(io.BytesIO(data),read_only=True,data_only=True)
linked=[]
for k,row in enumerate(wb['Sheet2'].values,1):
    if k not in target:continue
    r=target[k]
    assert key(terms(row[0]))==key(terms(r.formula))
    linked.append([r.line,k,*row])
wb.close()
assert len(linked)==14 and sum(rec[3]=='Ribbon' for rec in linked)==2
assert all(str(rec[4]) in ['Unknown','None'] if rec[3]=='BMG' else rec[4]==.2 for rec in linked)
pd.DataFrame(linked,columns=['acs_line','D12W_line','formula','class','D_max','dTx','unlabeled']).to_csv(P/'D12W.csv',encoding='utf-8-sig',index=False)
(P/'D12W.json').write_text(json.dumps(dict(archive=archive.as_posix(),sha256=sha(archive),sheet='datasets/BMG_master - V2.xlsx / Sheet2',book_sha256=hashlib.sha256(data).hexdigest(),doi='10.6084/m9.figshare.15160197',matches=len(linked)),indent=2),encoding='utf8')
(P/'source.json').write_text(json.dumps({'app':'https://doi.org/10.1021/acs.jcim.4c00873.s002','file':str(src),'hash':sha(src),'input':len(g),'BMG':int(g['Phase Formation'].eq('BMG').sum()),'missing_dmax':len(a),'n_elements':dict(sizes),'status':b.status.value_counts().to_dict()},indent=2),encoding='utf8')
