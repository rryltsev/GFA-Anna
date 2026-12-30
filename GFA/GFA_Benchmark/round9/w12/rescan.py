"""Reconcile syntax failures, recheck old rows and compare new supplements by formula, DOI and value."""
import sys,json,hashlib,pandas as pd,numpy as np,re
from round8.strict import key,historic,normalize,parse,R,data,sha
from round9.w12.supp.readers import *
from round9.w12.normalize import unpack,test
N=D.parent;W=N.parent;U=W/'w10/supp'
def rd(p,sep=','):return pd.read_csv(p,dtype=str,keep_default_na=False,sep=sep)
def save(t,p,record):
    p=N/(p+'.csv')
    if record:t.to_csv(p,encoding='utf-8-sig',index=False)
    assert rd(p).equals(t.astype(str)),p
def observation(i,s,r,v,dc,ref='',qc=''):
    return dict(source=str(i),sheet=s,row=str(r),raw=v,diameter=dc,ref=ref,qc=qc)
def new():
    for i,j,c,y,r,m in [(2247,1,0,1,None,1),(2299,1,0,3,None,1),(4446,3,2,1,3,1),(4691,2,0,13,None,2)]:
        for k,t in enumerate(table(i,j,m)[1:],2):yield observation(i,f'mmc{m} T{j}',k,t[c],t[y],t[r] if r else '')
    for i,m,c,y,r in [(4446,2,1,18,20),(4691,1,2,6,1),(5263,1,0,1,2),(4445,1,1,2,None)]:
        p=grab(i,'xlsx',m) if i!=4445 else D/'4445_A.xlsx'
        s,rows=next(excel(p));j=3 if i==4445 else 2
        fill={}
        if i==4691:
            docx=openpyxl.load_workbook(p,data_only=True)
            for h in docx.active.merged_cells.ranges:
                assert h.min_col==h.max_col==2
                for k in range(h.min_row+1,h.max_row+1):
                    assert not rows[k-1][1] and k not in fill
                    fill[k]=h.min_row
            docx.close()
        for k,t in enumerate(rows[j-1:],j):
            if not any(t):continue
            ref=rows[fill.get(k,k)-1][r] if r else ''
            yield observation(i,f'mmc{m} '+s,k,t[c],t[y],ref,'merged B'+str(fill[k]) if k in fill else '')
    for s,rows in excel(grab(4703,'xlsx',2)):
        if s=='Table S4':continue
        j=2 if s=='Table S2' else 3
        for k,t in enumerate(rows[j-1:],j):
            yield observation(4703,'mmc2 '+s,k,t[0],t[1 if s=='Dataset S2'else 4],' '.join(t[7:9])if s=='Table S2' else '')
    p=pages(grab(2297,'pdf'));cols=p[1].split()[4:29];assert cols[0]=='Fe'and cols[-1]=='Ta'
    n=0
    for i,pg in enumerate(p[1:16],2):
        for text in re.split(r'(?=\b\d+ \[\d+\])',pg)[1:]:
            v=text.split();n+=1;assert n==int(v[0])
            if len(v)!=29:flag='column count='+str(len(v)-4)
            else:
                try:
                    f=unpack(v[2])
                    flag=';'.join(k for k,a in zip(cols,map(float,v[4:]))if abs(f.get(k,0)-a)>.00051)
                    if flag:flag='fraction discrepancy '+flag
                except ValueError:flag='formula issue'
            yield observation(2297,'mmc1 p'+str(i),n,v[2],v[3],v[1],flag)
    assert n==480
    for n in ['6736aws','6736g']:
        ts=doc(D/(n+'.docx'))[1][0]
        assert len(ts)==714 and ts[0][4]=='Dmax'
        for k,t in enumerate(ts[1:],2):yield observation(6736,n+' T1',k,t[0],t[4])
        s,rows=next(excel(D/(n+'.xlsx')))
        assert rows[0][-1]=='Y (Dmax)' and sum(bool(t[1])for t in rows[1:])==715
        for k,t in enumerate(rows[1:],2):
            if t[1]:yield observation(6736,n+' '+s,k,t[1],t[-1])
    for i,page in enumerate(pages(D/'7631.pdf')[9:13],10):
        raw=page.split('Dc(mm)')[1].split('Generated')[0].split()
        assert len(raw)==[8,28,36,16][i-10]
        for k in range(0,len(raw),2):
            yield observation(7631,'p%d Table S%d'%(i,i-7),k//2+1,raw[k],raw[k+1])
def prev():
    for a in rd(W/'catalog/errors.csv').itertuples():yield observation(a.source,'catalog',a.row,a.raw,a.label)
    for a in rd(U/'extracted.csv').itertuples(index=False):yield observation(a.index,'w10 '+a.sheet,a.row,a.formula,a.diameter,a.ref,a.state)
def make():
    test()
    strict,_=data();h,dois,comps,sup=historic()
    mask=set((R/'mining/excluded.txt').read_text().splitlines());assert len(mask)==762
    def k(s):return key(normalize(parse(s)))
    existing=[R/'Резерв.csv',W/'Резерв_01.csv']+[W/f'w{i:02}/Резерв_{i:02}.csv' for i in range(2,12)]
    pr={k(x) for f in existing for x in rd(f,';')['Состав, ат.%']};assert len(pr)==105
    old={k(x.replace(" ",""))for x in rd(W/'catalog/leads.csv').formula}
    old|=set(rd(U/'extracted.csv').query("state=='candidate'").key)
    def screen(v):
        try:positive='1'if float(v['diameter'])>0 else '0'
        except ValueError:positive='?'
        v.update(positive=positive,system='',n='',key='',registered='',prior_lead='')
        try:z=unpack(v['raw'])
        except ValueError as e:v['state']=str(e);return v
        s='-'.join(z);n=len(z)
        v.update(n=str(n),system=s)
        if n!=3:v['state']='other cardinality'
        elif s in mask or s in h or any(set(z)<=a for a in sup)or s in ('B-Co-Ta','Cu-Ga-La'):v['state']='excluded'
        elif s in set(strict.system):v['state']='accepted system'
        else:
            a=key(z);assert a not in comps
            v.update(key=a,registered=str(int(a in pr)),prior_lead=str(int(a in old)),state='outside')
        return v
    a=pd.DataFrame([screen(v)|dict(stream=label)for label,it in [('catalog',prev()),('supp',new())]for v in it])
    a.loc[a.sheet.str.startswith('w10 '),'stream']='w10'
    return a
def main(record=False):
    a=make()
    b=a.query("state=='outside' and positive=='1'").reset_index(drop=True)
    c=b.groupby(['system','stream','source'],as_index=False).agg(rows=('row','size'),compositions=('key','nunique'),values=('diameter','nunique'),in_reserve_rows=('registered',lambda f:sum(f=='1')),seen_rows=('prior_lead',lambda f:sum(f=='1')))
    for t,n in [(a,'formulas'),(b,'leads'),(c,'by_source')]:save(t,n,record)
    print(a.groupby('stream').size().to_dict(),len(b),b.system.nunique(),b.key.nunique())
    print('Unseen positive formulas by source:',b.query("prior_lead=='0' and registered=='0'").groupby('source').key.nunique().to_dict())
if __name__=='__main__':main('--record'in sys.argv)
