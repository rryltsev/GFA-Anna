"""Audit deposited tabular data locally. Never import code or unpickle files from deposits."""
from pathlib import Path as P
from collections import Counter,defaultdict
import openpyxl,json,pandas as pd,numpy as np,zipfile,re,sys,hashlib
from gfa_bench.data import parse
from round9.w05.catalog.extra import filters
D=P('round9/w05/catalog');Q=P('round9/catalog')
blocked=set(P('round8/mining/excluded.txt').read_text().splitlines())
def emit(name,t):
    blob=t.to_csv(index=False,lineterminator='\n').encode('utf-8-sig')
    if '--record'in sys.argv:(D/name).write_bytes(blob)
    assert blob==(D/name).read_bytes(),name
def load(n):return json.loads((D/n).read_bytes())
def system(s):
    p=parse(s.replace(' ','').replace('[','(').replace(']',')'))
    assert min(p.values())>0
    return '-'.join(sorted(p))
def active(s):
    if s=='Al40Cu60T':return '' # T is not a chemical element, do not impute Ti or Ta
    p=parse(''.join(s.split()).translate(str.maketrans('[]{}','()()')))
    return '-'.join(sorted(k for k,v in p.items()if v>0))
def check():
    assert len(blocked)==762
    for name in ['public.jsonl','access.jsonl']:
        for row in map(json.loads,(D/name).read_text().splitlines()):
            if row.get('code')==200 and 'sha256'in row:
                assert hashlib.sha256((D/(row.get('name')or row['file'])).read_bytes()).hexdigest()==row['sha256']
    for fn in ['mdy.json','iron.json']:
        for row in load(fn):
            n=row['filename']
            if n.startswith('EM')or n.endswith('.zip'):continue
            p=D/n.replace(' ','_')if fn=='mdy.json'else next(D.glob('Fe_'+row['id'][:7]+'.*'))
            assert hashlib.sha256(p.read_bytes()).hexdigest()==row['content_details']['sha256_hash']
    meta={};index=defaultdict(list);queries=[]
    for i,query in enumerate(filters):
        parts=sorted(D.glob('dc'+str(i)+'_*.json'))
        s=set();n=load(parts[0].name)['meta']['total']
        count=0
        for p in parts+(sorted(D.glob('part*.json'))if i==0 else []):
            for row in load(p.name)['data']:
                b=row['attributes'];k=b['doi'].lower()
                if k not in s:index[k].append(str(i))
                s.add(k);meta[k]=b;count+=p in parts
        assert len(s)==n
        queries.append([i,query,n,count,len(s)])
    assert len(index)==594 and sum(x[-1]for x in queries)==717
    emit('query.csv',pd.DataFrame(queries,columns=['id','query','expected','first_pull','unique_recovered']))
    emit('registry.csv',pd.DataFrame([[k,'|'.join(index[k]),v.get('publicationYear'),v.get('publisher'),v['titles'][0]['title'].strip(),v.get('url')]for k,v in sorted(meta.items())],columns=['doi','queries','year','publisher','title','url']))
    print('DataCite',len(meta),'unique DOIs; first query',queries[0][2:])
def audit():
    checks=[];table=[]
    f=openpyxl.load_workbook(D/'aourag.xlsx',read_only=True,data_only=True)
    a=list(f['Master_Database'].values)[1:];audit=list(f['P34_Metric_Audit'].values)[1:];f.close()
    assert len(a)==276 and len(audit)==13
    assert {r[0]for r in audit}=={r[0]for r in a if r[10]!=None}
    assert sum(x[9]!=None for x in a)==239
    for i,x in enumerate(a,2):
        z=x[2];key=x[0]
        if ','in z:
            assert '(Cu,Ni)'in z and all(system(z.replace('(Cu,Ni)',m))in blocked for m in ['Cu','Ni'])
            table.append([i,key,z,'ambiguous',x[9],x[10],x[13],x[15],True]);continue
        s=system(z)
        if s.count('-')==2:table.append([i,key,z,s,x[9],x[10],x[13],x[15],s in blocked])
    assert len(table)==102 and all(z[-1]for z in table)and sum(z[3]=='ambiguous'for z in table)==3
    emit('aourag_candidates.csv',pd.DataFrame(table,columns='row id normalized system dc_mm thickness_mm geometry doi blocked'.split()))
    checks.append(['Zenodo 22848120',276,99,0,'239 dc_mm, 13 thickness, 3 ambiguous Pr formulas excluded'])
    iron=pd.read_csv(next(D.glob('Fe_*.csv')))
    assert len(iron)==481 and iron.isna().all(axis=1).sum()==1
    iron=iron.dropna(how='all');v=iron.iloc[:,4:]
    assert iron.loc[v.isna().any(axis=1),'ID'].tolist()==[265] and (v<0).sum().sum()==0
    assert v.isna().sum().loc[lambda c:c>0].to_dict()==dict(Sn=1,Ta=1)
    assert (v.loc[iron.ID==265]>0).sum(1).item()==7
    tri=iron.loc[(v>0).sum(1)==3].copy()
    tri['system']=tri.Alloy.map(system)
    assert len(tri)==4 and set(tri.system)<=blocked and set(tri.index)==set(iron[iron.Alloy.str.findall(r'[A-Z][a-z]?').map(lambda v:len(set(v)))==3].index)
    assert all('-'.join(sorted(v.columns[v.loc[i]>0]))==s for i,s in tri.system.items())
    emit('iron_candidates.csv',tri[['ID','Ref.','Alloy','Dmax','system']])
    checks.append(['Mendeley jy9skrx74g.5',480,4,0,'empty record removed, verified by nonzero fractions'])
    b=pd.read_csv(next(D.glob('26709074*')),usecols=['composition','tx','tg','tl','dmax'])
    b.insert(0,'record',b.index+2);b['system']=b.composition.map(system)
    tri=b[b.system.str.count('-')==2]
    assert len(b)==747 and len(tri)==179 and set(tri.system)<=blocked and (b.dmax>0).all()
    b['tx_lt_tl_lt_tg']=(b.tx<b.tl)&(b.tl<b.tg)
    assert list(b[~b.tx_lt_tl_lt_tg].record)==[347,612,673]
    # Exact composition (no renormalization), D, temperatures. No edit to labels.
    code=lambda z:tuple(sorted((k,round(v,7))for k,v in z.items()if v>0))
    stock=pd.read_csv('data/bulk.csv',low_memory=False)
    src=defaultdict(set)
    for r in stock.dropna(subset=['Tg','Tx','Tl','low']).itertuples():
        src[(code(json.loads(r.composition)),r.low,r.Tg,r.Tx,r.Tl)].add(r.source)
    for s,cols in [('names',['tg','tx','tl']),('permuted',['tx','tl','tg'])]:
        b[s]=['|'.join(sorted(src[(code(parse(r.composition.replace(' ',''))),r.dmax,*[getattr(r,c)for c in cols])])) for r in b.itertuples()]
    print('Schultz exact matches',b[['names','permuted']].ne('').sum().to_dict())
    emit('schultz.csv',b)
    checks.append(['Figshare 14171255',747,179,0,'temperatures require independent confirmation'])
    old=pd.read_csv(next(D.glob('12978419*')),usecols=['Material compositions','Trg'])
    old['system']=old.iloc[:,0].map(system)
    u=old[old.system.str.count('-')==2];z=u[~u.system.isin(blocked)]
    assert len(old)==585 and len(u)==217 and z.index.tolist()==[480] and z.Trg.item()==.626 and z.system.item()=='Al-Fe-Sm'
    checks.append(['Figshare 7017254',585,217,1,'Sm60Fe30Al10 row 482 has Trg only'])
    md={}
    for t in ['CTT','Dmax','GFA']:
        b=pd.read_excel(Q/'ci4c00873_si_002.xlsx',sheet_name=t+'s'if t=='CTT'else t)
        v=pd.read_csv(D/(t+'_Dataset.csv'))
        pd.testing.assert_frame_equal(v,b,check_exact=True)
        md[t]=v
        w=v.iloc[:,0].map(active)
        checks.append(['Mendeley t4bf9fb9hd.1 '+t,len(v),sum(w.str.count('-')==2),sum((w.str.count('-')==2)&~w.isin(blocked)),'same full table as ACS, row order, missing values and data'])
    v=md['GFA'].merge(md['Dmax'],validate='1:1')
    v['system']=v.iloc[:,0].map(active)
    t=v[(v.system.str.count('-')==2)&~v.system.isin(blocked)&(v['Phase Formation']=='BMG')]
    assert len(t)==t.system.nunique()==8 and all(t.system.str.startswith('Al-Co-'))
    emit('mendeley_bmg.csv',t)
    with zipfile.ZipFile(D/'Zenodo_deposit_QSVM_GFA.zip')as arc:
        with arc.open('results/tables/dataset_with_descriptors.csv')as g:z=pd.read_csv(g,usecols=['formula','chemsys','D_max','phase'])
    c=pd.read_csv(Q/'r21_features_trainset_all.csv',usecols=['pretty_formula','D_max'])
    def pairs(x,k):return Counter(zip(x[k].str.replace(' ','',regex=False),x.D_max))
    assert len(c)==6398 and len(z)==5182 and not pairs(z,'formula')-pairs(c,'pretty_formula')
    pos=c.pretty_formula.map(active);c3=c[pos.str.count('-')==2]
    assert (z.formula.map(active)==z.chemsys).all()and len(c3)==5182 and pairs(c3,'pretty_formula')==pairs(z,'formula')
    assert all(abs(sum(parse(s.replace(' ','')).values())-100)<.05 for s in z.formula)
    assert (z.chemsys.str.count('-')==2).all()and z.phase.value_counts().to_dict()==dict(bulk=286,ribbon=3538,crystalline=1358)
    z['row']=z.index+2
    cross=z[(z.phase=='ribbon')&(z.D_max>.2)];assert len(cross)==27
    bulk=z[~z.chemsys.isin(blocked)&(z.phase=='bulk')]
    assert len(bulk)==19 and bulk.chemsys.nunique()==12 and bulk.groupby('chemsys').size().loc[lambda g:g>=5].to_dict()=={'Al-C-La':5}
    emit('qsvm_bulk.csv',bulk);emit('qsvm_labels.csv',cross)
    # Save exact overlaps for next wave. Keep the numeric class labels separate.
    idx=lambda x:tuple(sorted(parse(x.replace(' ','')).items()))
    merged={idx(u):[g,val] for u,g,val,s in v[['Alloy Formula','Phase Formation','Dmax','system']].values if s.count('-')==2 and s not in blocked}
    focus=[]
    for a in z.itertuples():
        if a.chemsys in blocked:continue
        for seed in ('Cu-Zr','Nb-Ni','Ni-Ta','Cu-Hf'):
            if set(seed.split('-'))<=set(a.chemsys.split('-')):
                focus.append([seed,a.chemsys,a.formula,a.row,a.phase,a.D_max,*merged.get(idx(a.formula),['',''])])
    assert len(focus)==17 and sum(r[6]=='RMG' and r[7]==.1 and r[5]==.2 for r in focus)==16
    emit('pairs_next.csv',pd.DataFrame(focus,columns=['base','system','formula','qsvm_row','phase','R21','phase_MD','Dmax_MD']))
    checks.append(['Zenodo 24476151',5182,5182,sum(~z.chemsys.isin(blocked)),'all formula,D_max pairs present in R21'])
    out=pd.DataFrame(checks,columns=['source','n','ternary','outside_762_all_labels','note'])
    print(out.iloc[:,:4].to_string(index=False))
    emit('summary.csv',out)
if __name__=='__main__':check();audit()
