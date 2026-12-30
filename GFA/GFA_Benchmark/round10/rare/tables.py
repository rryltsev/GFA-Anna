"""Read and verify by default. --save writes CSVs only into this folder."""
from probe import root,out,q,ids,rows,file,sha,pages,fitz,re,csv,sys,json,Counter
from readings import articles, points
import io
from decimal import Decimal
from collections import defaultdict
from urllib.parse import unquote
def csvtable(name,header,data):
 buf=io.StringIO(newline='')
 writer=csv.writer(buf,delimiter=';')
 writer.writerow(header.split())
 for rec in data:
  assert len(rec)==len(header.split()),rec
  writer.writerow(rec)
 body=buf.getvalue().encode('utf-8-sig')
 dst=out/(name+'.csv')
 if sys.argv[1:]==['--save']:dst.write_bytes(body)
 assert dst.read_bytes()==body,name
 print(name,len(data))
assert ids==sorted(articles)
info=[]
for i in ids:
 raw=file(i)
 m=json.loads((root/f'round10/index/{i}/index.json').read_bytes())
 doi=q[i]['DOI']
 assert m['id']==i and m['sha256']==sha(raw) and m['expected'].lower()==doi.lower()
 assert unquote(q[i]['Ссылка']).lower()=='https://doi.org/'+doi.lower()
 text=pages(i)
 assert len(text)==m['pages']
 if doi.lower() in ''.join(''.join(text).lower().split()):identifier='DOI в тексте PDF'
 elif doi.lower() in m['title'].lower():identifier='DOI в метаданных PDF'
 elif m['title']=='PII: '+doi.split('/')[1]:identifier='PII в метаданных PDF совпадает с суффиксом DOI'
 else:
  assert i==59 and 'Nd60Co40' in m['title'] and '679–685' in text[0] and '18, No. 14 (2004)' in text[0]
  identifier='Сверено по названию, авторам и выходным данным, DOI из очереди'
 assets=sorted((out/'render').glob(f'{i}_*.png'))
 assert {int(re.search(r'_(\d+)',p.name)[1]) for p in assets}==set(map(int,articles[i][-1].split(',')))
 info.append([i,doi,q[i]['Статья'],q[i]['Ссылка'],identifier,raw.relative_to(root).as_posix(),m['sha256'],len(text),'|'.join('render/'+f.name for f in assets)])
csvtable('sources','id doi reference url check path sha256 pages assets',info)
csvtable('papers','id pages finding decision visual',[[i,*articles[i]]for i in ids])
print('PDF pages',sum(z[-2]for z in info),'checks',Counter(z[4]for z in info))
def key(f):
 terms=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
 assert ''.join(a+b for a,b in terms)==f,f
 return tuple(sorted((a,Decimal(b)) for a,b in terms))
def system(f):
 k=key(f)
 assert len(set(a for a,b in k))==len(k) and sum(b for a,b in k)==100,f
 return '-'.join(a for a,b in k)
mask=set((root/'round8/mining/excluded.txt').read_text('utf-8-sig').splitlines())
r8=rows(root/'round8/observations.csv',',')
nine={r['system']for r in r8}
prior=defaultdict(list)
for ref,ds in [('R8',rows(root/'round8/Резерв.csv')),('R9',rows(root/'round9/w15/Ночной_резерв.csv'))]:
 for n,r in enumerate(ds,2):
  k=key(r['Состав, ат.%'])
  val=r['Численный Dmax, мм'] or r['Граница, мм'] or 'sample '+r['Только размер образца, мм']
  prior[k].append(f'{ref}#{n} {val}')
assert len(mask)==762 and len(nine)==9 and sum(map(len,prior.values()))==115
for r in r8:prior[key(r['formula'])].append('R8 main '+r['Dmm'])
prot={11:'Cu injection',12:'compression control',13:'Cu mold',14:'Cu suction',15:'Cu Ar pressure',16:'Cu suction',17:'Cu suction',57:'Cu mold',59:'suction',60:'Cu suction',65:'Cu mold',69:'as cast',73:'suction',81:'Cu injection',88:'Cu die casting',89:'Cu Ar pressure',90:'Cu Ar pressure',103:'NA',106:'Cu low pressure'}
block=[]
byseries=defaultdict(list)
for i,f,v,sz,loc,note,t in points:
 s=system(f)
 assert len(s.split('-'))==3
 exact=approx=lower=upper=''
 if v.startswith('~'):typ='approx';approx=v[1:]
 elif v.startswith('>='):typ='lower';lower=v[2:]
 elif v.startswith('<'):typ='upper';upper=v[1:]
 elif v in ('sample','NA'):typ=v
 else:typ='exact';exact=v
 p=prot[i]
 if i==81:p+=(' 1' if sz else ' 2')
 if i==57 and 'Fe' in f:p+=' suction'
 if lower or upper:assert (lower or upper)==sz
 if typ=='exact':assert float(exact)>0
 if typ=='NA':assert not sz
 old=' | '.join(prior.get(key(f),[]))
 # Additional temperatures read directly from tables (blank = not transcribed or absent).
 supplemental={
 14:{'Pr55Ni20Al25':'487.0 523.1 776.7 823.5','Pr55Ni25Al20':'484.0 544.1 751.6 816.3',
 'Pr55Ni30Al15':'480.3 524.9 754.4 797.4','Pr60Ni25Al15':'463.7 492.5 752.1 834.2',
 'Pr60Ni30Al10':'_ 470.6 752.8 792.5','Pr65Ni20Al15':'_ 460.9 751.8 796.1','Pr65Ni25Al10':'_ 457.4 755.1 783.0'},
 59:{'Nd60Co35Al5':'476.3 497.4 _ 833','Nd60Co30Al10':'485.2 514.6 _ 823','Nd60Co25Al15':'490.2 524.3 _ 823'},
 60:{'Gd55Co17.5Al27.5':'600 656 952 1021','Tb55Co17.5Al27.5':'616 674 979 1085','Dy55Co17.5Al27.5':'635 702 1005 1138'},
 69:{'Lu55Al25Co20':'701 781 _ 1167','Tm55Al25Co20':'678 733 _ 1180'},
 90:{'Gd55Al25Co20':'589 655 942 971'}}
 if f in supplemental.get(i,{}):
  t=supplemental[i][f]
  loc+={59:'. PDF 5, табл. 1',60:', табл. 1',90:'. PDF 3, табл. 2'}.get(i,'')
 th=[s if s!='_' else '' for s in t.split()] if t else ['']*4
 series=(i,s,p)
 byseries[series].append((key(f),exact))
 block.append([i,s,f,typ,exact,approx,lower,upper,sz,p,loc,note,int(s in mask),int(s in nine),old,*th,q[i]['Ссылка']])
assert len(block)==len(set((a[0],a[1],key(a[2]),a[9])for a in block))
csvtable('compositions','id system formula kind Dmax_mm approx_mm ge_mm lt_mm sample_mm protocol locator comment mask762 old9 prior Tg_K Tx_K Tm_K Tl_K url',block)
checks=[]
for (i,s,p),d in sorted(byseries.items()):
 exact=[v for k,v in d if v]
 unequal=sum(Decimal(v)!=Decimal(w) for j,v in enumerate(exact) for w in exact[:j])
 ok=int(s not in mask|nine and len(exact)>=5 and unequal>=3)
 checks.append([i,s,p,len(d),len(exact),unequal,int(s in mask),int(s in nine),ok])
assert not any(a[-1]for a in checks)
csvtable('groups','id system protocol rows exact unequal_pairs mask762 old9 eligible',checks)
print('Counts',Counter(r[3]for r in block))
print('Out of mask and nine',Counter(r[3]for r in block if not r[12]and not r[13]))
print('Groups',len(checks),'max triples per group',max(a[4]for a in checks))
print('Chemistries',len(set(r[1]for r in block)),'different nominal formulas',len(set(key(r[2])for r in block)))
for a in block:
 if a[3]=='exact' or (not a[12]and not a[13]):print(a[:5],a[12:15])
excluded=[]
for j,(f,v,cite)in enumerate([
 ('Gd56Al24Co20',2,28),('Gd55Al25Ni20',2,29),('La55Al25Ni20',5,30),('Y56Al24Co20',1.5,17),
 ('Nd60Al10Co30',5,21),('Ce70Al10Cu20',2,4),('Nd60Al10Fe30',15,31),('Pr60Al10Fe30',6,32),
 ('Pr70Al10Fe20',1,32),('Sm60Al10Fe30','',33),('Tb65Fe25Al10','',34)],2):
  desc={21:'Напечатана ссылка на Kissinger (1957). Сверять с №57, выводы дают ≈5 мм с оговорками по XRD.',
        31:'См. №57, выводы дают ≈15 мм.',33:'Указана только лента. В №106 описана также смешанная структура Ø1.',
        34:'Лента.'}.get(cite,'Вторичное значение.')
  excluded.append([15,system(f),f,'borrowed_Dc_mm' if v else 'ribbon',v,f'PDF 4 (170), табл. 4, строка {j} [{cite}]',desc,q[15]['Ссылка']])
for name,f,tx,tp,th in re.findall(r'(A\d+) (Al[\d.]+Co[\d.]+Sm[\d.]+) ([\d.]+) ([\d.]+) (\d+)',pages(49)[3]):
 excluded.append([49,system(f),f,'ribbon_um',th,'PDF 4, табл. 3, '+name+', PDF 5, рис. 2','Только толщина ленты, мкм',q[49]['Ссылка']])
assert sum(row[0]==49 for row in excluded)==14
for j,(f,d)in enumerate([('Ce70Ga10Cu20',10),('Ce70Ga8.5Cu20Ni1.5',14),('Ce70Ga8.5Cu18.5Ni3',10),('Ce70Ga8.5Cu16.5Ni5',6),('Ce70Ga8.5Cu13Ni8.5',3),('Ce70Ga8.5Cu11Ni10.5',2)],1):
 assert f in pages(103)[1]
 excluded.append([103,system(f),f,'borrowed_Dc_mm',d,'PDF 2, табл. 1, строка '+str(j)+' [16]','Заимствование, контроль при Ga10' if j==1 else 'Заимствование, четыре элемента',q[103]['Ссылка']])
for x,dc in [(5,2.1),(10,3.7),(15,4.8)]:
 f=f'Nd60Co{40-x}Al{x}'
 excluded.append([59,system(f),f,'model_Zc_mm',dc,'PDF 5, табл. 1, PDF 6, x='+str(x),'Рассчитано авторами по корреляции',q[59]['Ссылка']])
csvtable('other','id system formula kind value locator reason url',excluded)
assert set(a[0]for a in block+excluded)==set(ids)
repeats=[]
for source,ident,example,cast,th in [
 ('CN100560774C',i,r['example'],r['cast_nominal'],[r[a+'_K'] for a in ('Tg','Tx','Tm','Tl')])
 for i in (16,17) for r in rows(root/'round9/w07/rare/family_37443050.csv',',')
]+[
 ('CN102605299A',81,r['cast'],r['RE']+'56Al26Co18',[r[a]for a in ('Tg','Tx','Tm','Tl')])
 for r in rows(root/'round9/w09/method/sm.csv',',')
]:
 for rec in block:
  if rec[0]==ident and rec[15:19]==th:
   repeats.append([ident,rec[2],rec[9],source,example,cast,int(key(cast)==key(rec[2])),*th,rec[10]])
assert Counter(r[0]for r in repeats)=={16:3,17:2,81:4}
csvtable('thermal_matches','id formula protocol patent example_or_cast patent_cast_nominal nominal_match Tg_K Tx_K Tm_K Tl_K locator',repeats)
