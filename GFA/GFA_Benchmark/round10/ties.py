"""Тематическая выписка микрозондовых таблиц, физические страницы PDF. Проекции на симплекс не корректируют исходные числа."""
from indexer import O,dump,rows
import re
from collections import Counter
import numpy as np
def page(i,j):
 return ' '.join((O/'index'/str(i)/'source.md').read_text('utf-8').split('## PDF ')[j].split())
def summary(i,j,tbl,T,seq,n,a,group,source):
 if not group:print('EMPTY',i,j,n);return
 sm=lambda g:np.asarray(g,dtype=float)
 v=sm(a); m=np.array([sm(k)for _,k in group])
 z=v/v.sum()*100
 y=m/m.sum(axis=1)[:,None]*100
 # minimal Euclidean discrepancy between measured whole specimen and combinations of measured product compositions
 errors=[]
 import itertools
 for k in range(1,len(m)+1):
  for c in itertools.combinations(y,k):
   u=np.array(c)
   mat=(u[1:]-u[0]).T;w=np.linalg.lstsq(mat,z-u[0],rcond=None)[0]
   if w.min(initial=0)>=-1e-8 and w.sum()<=1+1e-8:errors.append(np.linalg.norm(mat@w+u[0]-z))
 err=min(errors)
 for l,(lab,b) in enumerate(group):
  tag=[]
  if abs(v.sum()-100)>.21:tag.append('сумма сплава')
  if abs(m[l].sum()-100)>.21:tag.append('сумма фазы')
  if err>1:tag.append('расстояние >1')
  if i==92 and tbl=='3' and n=='14' and lab=='γ':tag.append('расхождение с рис. 13')
  result.append({'№ PDF':i,'PDF с.':j,'Табл.':tbl,'T':T,'Порядок':seq,'Сплав':n,'Вид состава':source,**{f'a{k}':s.replace('.',',')for k,s in enumerate(a,1)},'Фаза':lab,**{f'x{k}':s.replace('.',',')for k,s in enumerate(b,1)},'Сумма фазы':('%g'%m[l].sum()).replace('.',','),'Отклонение всего образца, ат.%':('%.3f'%err).replace('.',','),'Замечания':', '.join(tag)})
result=[]
vx=r'(?:\d{1,3}\.\d+|0|100)'
trip=' '.join([vx]*3)
for i,j,T,tbl,seq in [(80,15,'1473 K','5','Co Ni Ta'),(93,4,'1100 °C','II','Co Nb Ni'),(93,10,'900 °C','IV','Co Nb Ni')]:
 t=page(i,j);tt=re.compile(r'(?<!\S)([ABC]\d+) ('+trip+r') ([^\s]+) ((?:'+vx+r'|[—–]) .+)')
 for line in re.split('(?= [ABC][0-9]+ '+vx+' )',t):
  m=tt.search(line)
  if not m:continue
  n,a,labs,rem=m.groups()
  ls=labs.split('/')
  if i==93:ls=[{'k2':'λ2','k3':'λ3','k1':'λ1','s':'τ','c':'γ'}.get(k,k)for k in ls]
  ph=[(name,rem.split()[3*k:3*k+3])for k,name in enumerate(ls)]
  if len(ph[-1][1])<3 or re.search('—|–',' '.join(ph[-1][1])):print('bad',i,n,rem[:70]);continue
  summary(i,j,tbl,T,seq,n,a.split(),ph,'анализ сплава')
for i,first,last,T,tbl,seq in [(79,21,25,'1375 K','3','Co Ni Ta'),(79,28,32,'1200 K','6','Co Ni Ta'),(92,20,21,'1375 K','2','Co Ni Nb'),(92,22,24,'1200 K','3','Co Ni Nb')]:
 for j in range(first,last+1):
  t=page(i,j).replace('Со','Co').replace(' ׳',"' ").replace(' ״',"'' ").replace('µ','μ').replace('′',"'").replace('″',"''")
  t=re.sub(r'\s+',' ',t)
  a1=list(re.finditer(r'(?<!\S)(\d{1,2}[*a]?) ('+trip+r') (?=[αβλμγ(N])',t))
  for u,mm in enumerate(a1):
   n,a=mm.groups()
   b=t[mm.end():a1[u+1].start() if u+1<len(a1) else None]
   g=re.findall(r"([αβλμγ]'*|βNb|\(Ni,Co\)Ta2|Ni2Ta) ("+trip+r')(?= )',b+' ')
   summary(i,j,tbl,T,seq,n,a.split(),[(k,l.split())for k,l in g],'состав сплава')
for j in (5,6,7,8,9):
 t=page(84,j)
 if j==5:t=t.replace('AlNi (continued on next page)','AlNi 37.7494 45.4870 16.7636 τ5')
 if j==8:t=t.replace('ErNi5 (continued on next page)','ErNi5 0 89.5295 10.4706 Er2Ni17 8.3847 91.2533 0.3621 (Ni)')
 t=t.replace('– – – Liquid ','')
 for m in re.finditer(r'\b([AB]\d+) ('+trip+r') ((?:'+trip+r' [^ ]+ ?)+)',t):
  n,a,b=m.groups()
  g=re.findall('('+trip+r') ([^ ]+)',b)
  if n[0] not in 'AB' or not g:continue
  summary(84,{'A26':'5–6','B29':'8–9'}.get(n,j),'2' if n[0]=='A' else '3','600 °C'if n[0]=='A'else'700 °C','Al Ni Er',n,a.split(),[(k,l.split())for l,k in g],'номинал')
for z in result:
 if z['№ PDF']==84 and z['Сплав'] in ['B1','B2','B4','B5','B6','B7']:
  z['Замечания']='жидкость без координат, баланс не оценивать'
  z['Отклонение всего образца, ат.%']=''
for i in sorted(set(z['№ PDF']for z in result)):
 for tb in sorted(set(z['Табл.'] for z in result if z['№ PDF']==i)):
  t=[z for z in result if z['№ PDF']==i and z['Табл.']==tb];ns={int(re.findall(r'\d+',z['Сплав'])[0])for z in t}
  print(i,tb,len(ns),'points',len(t),'gaps',set(range(1,max(ns)+1))-ns,'phases',sorted(set(z['Фаза']for z in t)),'check',[(z['Сплав'],z['Замечания'])for z in t if 'сумма' in z['Замечания']][:3])
dump('Анализы_фаз.csv',result)
