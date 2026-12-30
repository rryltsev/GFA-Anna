from indexer import rows,dump,O,q
import re,collections
a=rows(O/'Dmax_аудит.csv')
t=[u for u in a if u['Допуск']=='вне маски • число']
def ck(s):
 r=re.findall(r'([A-Z][a-z]?)([\d.]+)',s)
 assert abs(sum(float(x)for _,x in r)-100)<.0001,s
 return tuple(sorted((i,round(float(v),6))for i,v in r))
g={}
for w in [8,9]:
 for i,z in enumerate(rows('round%d/Резерв.csv'%w),2):
  if z['Численный Dmax, мм']:
   g[z['Система'],ck(z['Состав, ат.%'])]=(z['Численный Dmax, мм'],f'R{w}, строка {i}')
out=[]
for u in t:
 n=int(u['№']);s=u['Система'];k=s,ck(u['Состав'])
 if k in g:
  assert float(g[k][0].replace(',','.'))==float(u['Dmax, мм'])
  src=g[k][1];state='подтверждение'
 else:
  assert n in (7,15,65)
  src={7:'R6, испытание Ø3',15:'R8, ≥4',65:'не найден в резервах R8/9'}[n]
  state='уточнение предела' if n!=65 else 'дополнение резерва'
  g[k]=u['Dmax, мм'],'R10'
 out.append({'Система':s,'Состав, ат.%':u['Состав'],'Численный Dmax, мм':u['Dmax, мм'],'№ PDF':n,'Что изменилось':state,'Прежде':src,'Метод':u['Метод'],'Локатор':u['Локатор'],'DOI':q[n]['Ссылка'],'Составов в этой работе':sum(z['Система']==s and z['№']==str(n) for z in t),'Пар в этой работе':0})
for u in out:
 d=[r['Численный Dmax, мм']for r in out if (r['Система'],r['№ PDF'])==(u['Система'],u['№ PDF'])]
 u['Пар в этой работе']=sum(x!=y for i,x in enumerate(d)for y in d[:i])
 u['Номиналов R8–10 без разделения протоколов']=sum(e[0]==u['Система']for e in g)
assert len(t)==12 and len(set(u['Система'] for u in t))==8
assert collections.Counter(z['Что изменилось']for z in out)=={'подтверждение':6,'уточнение предела':4,'дополнение резерва':2}
assert max(collections.Counter(s for s,k in g if s!='Ag-P-Pt').values())==3
dump('Резерв.csv',out)
print(collections.Counter(s for s,k in g))
print([(k['Система'],k['Прежде'])for k in out])
