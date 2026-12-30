"""Audit secondary datasets, without converting proxies to primary Dmax."""
from round9.catalog.trees import folder,listing,read
from round9.catalog.tables import targets9
import pandas as pd, numpy as np, re, json
from pathlib import Path
from hashlib import sha256
base=folder.parent.parent
blocked=set((base/'round8/mining/excluded.txt').read_text().splitlines())
known=set(pd.read_csv(base/'round8/observations.csv').system)
registry=pd.read_csv(base/'data/bulk.csv',low_memory=False)
def digest(d):
    z=sum(d.values())
    return tuple(sorted((k,round(v/z,6)) for k,v in d.items() if v>0))
prior=set(digest(json.loads(q)) for q in registry.loc[registry.high.gt(.2)&registry.system_bulk.str.count('-').eq(2),'composition'])
totals=[];labels=[];issues=[]
def parse(st):
    s=re.sub(r'\s+','',str(st))
    p=re.findall(r'([A-Z][a-z]?)([0-9.]+)?',s)
    if ''.join(''.join(t) for t in p)!=s or len(p)!=len(set(u[0] for u in p)):return {}
    return {e:float(a or 1) for e,a in p}
def parse_row(a,d):
    return {k:float(a[k]) for k in d if a[k]>0}
def audit(src,df,dc,formula='',low=0,role='',fields=None):
    raw=len(df);cnt=0;prox=0;n_eligible=0;systems=set();n_tern=0;out=set();bad=0
    df=df.copy()
    for idx,row in df.iterrows():
        y=pd.to_numeric(row[dc],errors='coerce')
        if not np.isfinite(y) or y<=0:continue
        cnt+=1
        if role and row[role]!='BMG':prox+=1;continue
        suspect=bool(low and abs(y-low)<1e-7)
        prox+=suspect
        vals=parse(row[formula]) if formula else parse_row(row,fields)
        if not vals or min(vals.values())<0 or abs(sum(vals.values())-100)>.25 and abs(sum(vals.values())-1)>.0025:
            if not suspect:
                issues.append([src,idx+2,row[formula] if formula else str(vals),y]);bad+=1
            continue
        canon=digest(vals)
        if len(canon)!=3:continue
        key='-'.join(k for k,v in canon)
        if not suspect:systems.add(key);n_tern+=1
        if key in blocked:continue
        if not suspect:n_eligible+=1;out.add(key)
        labels.append([src,idx+2,key,' '.join(f'{k}{round(v*100,4):g}' for k,v in canon),row[formula] if formula else json.dumps(vals),y,suspect,key in known,canon in prior])
    totals.append([src,raw,cnt,prox,bad,n_tern,len(systems),n_eligible,len(out)])
def csv(pattern):
    return pd.read_csv(next(folder.glob(pattern)),encoding_errors='replace',low_memory=False)
if __name__=='__main__':
    for fname,url in targets9():
        if fname.endswith('.md'):continue
        file=folder/fname
        assert file.is_file()
        assert any(q.get('sha256')==sha256(file.read_bytes()).hexdigest() and q['url']==url for q in map(json.loads,(folder/'access.jsonl').read_text(encoding='utf8').splitlines()))
    f=folder/'ci4c00873_si_002.xlsx'
    c=pd.read_excel(f,sheet_name='CTTs')
    a=pd.read_excel(f,sheet_name='Dmax')
    h=pd.read_excel(f,sheet_name='GFA')
    b=a.merge(h,on='Alloy Formula',how='left',validate='1:1',sort=False)
    assert len(a)==len(b) and (a['Alloy Formula']==b['Alloy Formula']).all() and b['Phase Formation'].notna().all()
    print('Dmax x GFA',b.groupby('Phase Formation').Dmax.agg(['count','min','max']))
    audit('ACS_Dmax',b,'Dmax','Alloy Formula',role='Phase Formation')
    audit('ACS_CTTs',c,'Dmax (mm)','Alloy')
    audit('R01',csv('r01_*.csv'),'Dmax(mm)','Alloy Modified')
    for i in ['03','18']:
        audit('R'+i,pd.read_excel(folder/('r'+i+'_DATA.xlsx'),usecols='A:I').dropna(how='all'),'Dmax','Alloy')
    for i in ['train','test']:
        data=csv('r08_'+i+'*.csv')
        audit('R08_'+i,data,'Dmax',fields=data.columns[1:-1])
    raw=csv('r11_Alloys*.csv')
    audit('R11',raw,'Dmax',low=.1,fields=raw.columns[2:-1])
    audit('R17',csv('r17_final*.csv'),'Y (Dmax)','Alloy')
    audit('R21',csv('r21_features_trainset*.csv'),'D_max','composition',low=.2)
    tab=pd.DataFrame(totals,columns='source raw positive class_or_possible_proxy malformed ternary systems eligible_rows eligible_systems'.split())
    lab=pd.DataFrame(labels,columns='source row system formula original label_mm possible_proxy retained_round8 present_registry'.split())
    tab.to_csv(folder/'screen.csv',index=False)
    lab.to_csv(folder/'leads.csv',index=False)
    pd.DataFrame(issues,columns=['source','row','raw','label']).to_csv(folder/'errors.csv',index=False)
    print(tab.to_string(index=False))
    q=lab[~lab.possible_proxy]
    g=q.groupby('system').agg(n=('formula','nunique'),rows=('formula','size'),old=('present_registry','sum'),minmm=('label_mm','min'),maxmm=('label_mm','max')).sort_values(by='n',ascending=False)
    print(g.to_string()[:2600]);print('total',g.n.sum())
    g.to_csv(folder/'summary.csv')
