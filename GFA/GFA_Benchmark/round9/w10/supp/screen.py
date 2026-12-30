"""Re-extract ternary candidates from the secondary tables by locator."""
from round9.w10.supp.local import *
from round8.strict import key,normalize,parse,historic,data
import openpyxl,zipfile,xml.etree.ElementTree as et,math
def word(i):
    with zipfile.ZipFile(D/f'{i}_mmc1.docx')as z:
        doc=et.fromstring(z.read('word/document.xml'))
        for table in doc.findall('.//{*}tbl'):
            yield [[''.join(s.text or ''for s in cell.findall('.//{*}t')).strip()for cell in r.findall('./{*}tc')]for r in table.findall('./{*}tr')]
def stream():
    for i,j in [(2310,3),(4436,1)]:
        table=list(word(i))[j-1]
        start=2 if i==2310 else 3
        assert 'Dmax'in table[start-2][-1 if i==2310 else -3]
        for n,row in enumerate(table,start=1):
            if n<start or (i==4436 and (len(row)!=15 or 'Dmax' in row[-3])):continue
            yield i,'T'+str(j),n,row[0],row[-1 if i==2310 else -3],row[-1]if i==4436 else ''
    for i,col,dc,skip,count in [(3555,0,8,1,1),(3579,1,2,2,1),(3878,0,14,2,2)]:
        wb=openpyxl.load_workbook(D/f'{i}_mmc1.xlsx',read_only=True,data_only=True)
        for ws in wb.worksheets[:count]:
            for n,row in enumerate(ws.values,1):
                if n==skip:assert 'Dmax' in row[dc]
                if n<=skip or all(v in (None,'')for v in row):continue
                yield i,ws.title,n,row[col],row[dc],''
        wb.close()
def main():
    prior_h,oldsource,oldpoint,sup=historic()
    exclude=set(P('round8/mining/excluded.txt').read_text().splitlines())
    strict=set(data()[0].system)
    assert len(exclude)==762 and len(strict)==9
    raw=[];match=defaultdict(list)
    for a in read(P('data/bulk.csv')):
        if not a['formula']:continue
        try:k=key(normalize(parse(a['formula'])))
        except Exception:continue
        match[k].append((a['source'],a['low'],a['high']))
    for i,wh,n,formula,x,ref in stream():
        k=s=tot='';state='syntax'
        v=re.sub(r'\s+','',str(formula)).replace('，','.')
        try:p=parse(v)
        except ValueError:p=None
        if p:
            tot=str(round(sum(p.values()),5));s='-'.join(sorted(p))
            if len(p)!=3:state=str(len(p))+' elements'
            elif min(p.values())<=0:state='nonpositive'
            else:
                k=key(normalize(p)) if abs(sum(p.values())-100)<.050000001 else 'check_sum'
                state='excluded'if s in exclude else 'accepted_system'if s in strict else 'candidate'
                if s not in exclude:assert s not in prior_h and not any(set(p)<=a for a in sup) and s not in {'Cu-Ga-La','B-Co-Ta'} and k not in oldpoint
        try:y=float(x);good=math.isfinite(y) and y>0
        except Exception:good=False
        prev=match.get(k,[])
        raw.append([i,wh,n,formula,x,ref,s,tot,k,state,int(good),'|'.join(sorted(set(v[0]for v in prev))),'|'.join(sorted(set(v[0]for v in prev if good and v[1]==v[2]and v[1]and abs(float(v[1])-y)<1e-7)))])
    write('extracted','index sheet row formula diameter ref system suma key state positive matched_formula matched_D',raw)
    print(sorted(Counter((r[0],r[9])for r in raw).items()))
    rows=[]
    for (i,s,st) in sorted({(r[0],r[6],r[9])for r in raw if r[8]}):
        z=[r for r in raw if r[0]==i and r[6]==s and r[8]]
        b=[r for r in z if r[10]]
        rows.append([i,s,st,len(z),len(b),len({r[8]for r in b if r[8]!='check_sum'}),len({float(r[4])for r in b}),sum(bool(r[-2])for r in b),sum(bool(r[-1])for r in b)])
    write('counts','id system state rows pos unique_comps unique_values known_formula known_diameter',rows)
    print('candidates',[(r[0],r[1],r[5])for r in rows if r[2]=='candidate'])
    tbl=list(word(3805))[3]
    assert tbl[0][-3]=='tc (μm)'
    write('ribbons','table row alloy tc_um',[[4,n,r[0],r[-3]]for n,r in enumerate(tbl[1:],2)])
if __name__=='__main__':main()
