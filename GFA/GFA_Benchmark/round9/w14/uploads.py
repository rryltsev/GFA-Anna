"""Coordinate-based rereading of six PDFs and the two journal tables linked to CN101736209B."""
from .audit import *
import pymupdf
param=[('LaC',3,140,187,290,'La'),('LaGa',3,698,740,340,'X'),('Mo',5,93,128,575,'Co'),('W',4,98,156,290,'Co'),('Nb',3,125,167,575,'Co'),('Mg',2,565,735,580,'')]
def lines(file,page,a,b,xmax,prefix):
 with pymupdf.open(file)as f:
    w=[v for v in f[page-1].get_text('words')if a<=v[1]<=b and v[0]<xmax]
 for h in sorted(w,key=lambda v:v[1]):
    if h[0]<85 and h[4].startswith(prefix):
        yield round(h[1],2),[v[4]for v in sorted(w)if abs(v[1]-h[1])<2]
def six(rec=False):
 data=[];e=[];pages=0
 for (nm,info),(u,p,a,b,xmax,prefix)in zip(js(A/'sources/source.json').items(),param,strict=True):
    f=A/'sources'/nm
    assert sha(f)==info['sha256']
    with pymupdf.open(f)as pdf:assert len(pdf)==info['pages'];pages+=len(pdf)
    if rec:
        e.append([nm,info['doi'],info['pages'],sha(f),sha(info['original'])])
    for n,(y,z)in enumerate(lines(f,p,a,b,xmax,prefix),1):
        code=str(n);c=z[0];status='rod'
        if u=='LaGa':
            assert z[:2]==['X','='];code=z[2];x=int(code)
            c=f'La60Al{30-x}'+('Ga'+code if x else '')+'C10'
            z=[c,*z[3:]];status='quaternary' if x else'duplicate'
        if u=='Mg':
            code,c=z[:2];z=z[1:]
            if code in ('2','3','7'):status='ribbon'
            elif code=='6':status='upper'
        if u in ('LaC','LaGa','Mg'):val,tg,tx,tm,tl,dt=z[1:7]
        if u in ('Mo','W'):tg,tx,dt,tl,tm=z[1:6];val=z[-1]
        if u=='Nb':val,tg,tx,tl,dt=z[1:6];tm=''
        assert sum(parse(c).values())==100
        data.append([u,p,code,c,val,tg,tx,tm,tl,dt,status,nm,y,info['doi']])
 assert pages==32 and len(data)==36
 if rec:save('digests.csv','file doi pages archive original',e,rec)
 hashes=rows(D/'digests.csv')
 assert len(hashes)==6 and all(t['original']==t['archive']==sha(A/'sources'/t['file']) for t in hashes)
 # The raw readings above are complete before the first lookup in the model tables.
 old=rows(A/'tables.csv')
 mask,_,_=inputs()
 included={r['formula']:F(r['low'])for r in rows(R/'observations.csv')}
 h='paper pdf_page code formula Dmm Tg Tx Tm Tl delta_printed status'.split()
 results=[];errors=[]
 for v,t in zip(data,old,strict=True):
    for col,val in zip(h,v):
        if col=='Dmm' and not val.startswith('<'):assert F(t[col])==F(val)
        else:assert t[col]==str(val),(t['formula'],col,t[col],val)
    c=parse(v[3]);s='-'.join(c)
    reason={'ribbon':'лента','upper':'граница','quaternary':'четыре элемента','duplicate':'повтор состава'}.get(v[10],'')
    if not reason:
        if s in mask:reason='подмножество D06'
        else:
            assert included[v[3]]==F(v[4]);reason='R8'
    dt=F(v[6])-F(v[5])
    if dt!=F(v[9]):errors.append((v[3],F(v[9]),dt))
    results.append([*v[:4],v[4].replace('.',','),*v[5:12],str(v[12]).replace('.',','),v[13],str(dt),reason])
 assert errors==[('Co59Mo28B13',57,47),('Co54W27B19',65,55)]
 assert sum(v[-1]=='R8'for v in results)==12
 save('Шесть_PDF.csv',['Код','PDF с.','Строка','Формула','Размер, мм','Tg, K','Tx, K','Tm, K','Tl, K','ΔTx печ., K','Вид','Файл','y, pt','DOI','Tx−Tg, K','Решение'],results,rec,';')
 print('Sources 6 pages',pages,'independent lines',len(results),'decisions',dict(collections.Counter(v[-1]for v in results)))
def journals(rec=False):
 t={v['formula']:v for v in rows(D/'patent/transcription.csv')};matches=[]
 for name,file,page,a,b,x,doi in [
 ('Li2010',W/'w12/alloys/Tr1.pdf',3,355,451,590,'10.1007/s11433-010-0138-6'),
 ('Wang2009',P('round4/light/YbWang09.pdf'),2,102,160,300,'10.1063/1.3075062')]:
    for y,z in lines(file,page,a,b,x,'Yb'):
        c,d,g,h=z[:4];r=t[c]
        if name=='Li2010':dt,m,l,trg,gamma=z[4:9]
        else:m,dt,trg=z[4:7];l=gamma=''
        assert F(d)==F(r['D'])
        diff=[k for k,v in zip(('Tg','Tx','Tm','Tl','dTx'),(g,h,m,l,dt))if v and F(r[k])!=F(v)]
        assert diff==(['Tg','Tm']if r['i']=='2'else[])
        assert (F(h)-F(g)==F(dt))==(r['i']!='2')
        matches.append([name,doi,page,y,r['i'],c,len(parse(c)),d,g,h,m,l,dt,F(h)-F(g),trg,gamma,r['Tg'],r['Tm'],','.join(diff)])
 assert len(matches)==13 and len({v[5]for v in matches})==8
 assert len({v[5]for v in matches if v[6]==3})==3
 save('patent/journals.csv','journal doi pdf_page y patent_no formula arity Dmm Tg Tx Tm Tl print_delta Tx_Tg Trg gamma patent_Tg patent_Tm thermal_differences',matches,rec)
 print('Journal links',len(matches),'distinct',len({v[5]for v in matches}),'ternary IDs',sorted({v[4]for v in matches if v[6]==3}))
def main(rec=False):
 six(rec);journals(rec)
if __name__=='__main__':main('--record'in sys.argv)
