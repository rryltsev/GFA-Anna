"""Из GFA_Benchmark: python -B round10/calc.py. Только локальные исходные данные."""
from pathlib import Path as P
import sys,csv,json,re,runpy,math,itertools,hashlib
from fractions import Fraction as F
from statistics import mean
import numpy as np
sys.path.insert(0,str(P.cwd()))
from gfa_bench.phys_phases import redistribute
from scipy.spatial import ConvexHull
from indexer import O,rows,dump
ranks=runpy.run_path('round9/w16/phases/check.py',run_name='aux')['ranks']
J=lambda p:json.loads(P(p).read_bytes())
models=J('round9/w13/phase_models.json')
D=rows('round9/Dmax.csv')
R={r['Система']:r for r in rows('round9/Системы.csv')}
base={i['obs_id']:i for i in csv.DictReader(P('round8/predictions.csv').open(encoding='utf-8-sig'))}
old=rows('round9/w16/phases/H15.csv')
def number(x):return float(x.replace(',','.'))
def fnum(x):return ('%.10g'%x).replace('.',',')
def calc_data(s):
 r=[a for a in D if a['Система']==s]
 x=np.array([[float(F(a[f'x{i} (точно)'])) for i in range(1,4)]for a in r])
 y=np.array([number(a['Dmax, мм'])for a in r])
 return r,x,y
def score(x,c):
 good=np.array([a for a in c if min(a)>1.e-8])
 return -50*abs(x[:,None,:]-good).sum(2).min(1)
def position(s,formula):
 if isinstance(formula,str):
  t=re.findall('([A-Z][a-z]?)([0-9.]*)',formula)
  assert ''.join(a+b for a,b in t)==formula
  w={k:float(v or '1')for k,v in t}
  assert set(w)<=set(s.split('-'))
  a=np.array([w.get(i,0)for i in s.split('-')])
 else:a=np.array(formula,float)
 return a/a.sum()
def run(c,r,p):
 q=r/np.mean(r);g=(p*p)@q
 hull=ConvexHull(np.c_[p[:,:2],g])
 w=hull.equations[hull.equations[:,2]<-1e-10]
 planes=-w[:,[0,1,3]]/w[:,2,None]
 ans=[redistribute(x,r,planes,.15) for x in c]
 assert all(y['status'] in ('ok','boundary')for y in ans)
 z=np.array([y['at_frac']for y in ans]); b=np.array([y['products']for y in ans])
 assert abs(.85*z+.15*b-c).max()<1e-9 and min(z.min(),b.min())>=-1e-7
 return z,b,max(y['residual']for y in ans)
results=[];profiles=[];catalog=[];centres=[];flips_detail=[];diagnostics=[]
def sign(x):return 0 if abs(x)<=1e-9 else (1 if x>0 else -1)
def test(scope,s,case,refs,desc,add=(),drop=(),segments=()):
 m=models[scope]['core'][s]
 assert s.split('-')==m['elements']
 names=m['phase_names']; assert set(drop)<=set(names)
 points=[v for k,v in zip(names,m['phases'])if k not in drop]
 r,x,y=calc_data(s);rad=np.array(m['radii'])
 for v in add:points.append(position(s,v))
 for v in add+sum(segments,()):
  catalog.append({'Система':s,'Сценарий':case,'№ PDF':refs,'Номинал или доли':str(v),**{f'x{i}':fnum(d) for i,d in enumerate(position(s,v),1)}})
 for n in ([2,11,101,501] if segments else [0]):
  p=np.array(points+[list(k)for l,u in segments for k in np.linspace(position(s,l),position(s,u),n)])
  p=np.unique(p.round(13),axis=0)
  for method in ['H','HE']:
   h=np.array(m['centres'][method]);z,b,res=run(h,rad,p)
   v=score(x,z);un=score(x,h);npair,con,hit,count=ranks(y,v);_,c0,hit0,_=ranks(y,un)
   if case=='core':
    assert np.max(abs(z-np.array(m['centres'][method+'15'])))<2e-7,(s,method,z)
    if method=='H':
     assert max(abs(v[i]-float(base[a['obs_id']][scope+'_core']))for i,a in enumerate(r))<1e-6
     assert abs(number(R[s]['C(H)'])-float(c0))<5.1e-7
   assert npair==int(R[s]['Пар'])
   oldscore=score(x,m['centres'][method+'15'])
   flips=sum((sign(v[i]-v[j])!=sign(oldscore[i]-oldscore[j])) for i,j in itertools.combinations(range(len(y)),2) if y[i]!=y[j])
   results.append(dict(scope=scope,system=s,scenario=case,ref=refs,detail=desc,grid=n,n_coords=len(p),method=method,n=len(y),pairs=npair,C0=fnum(c0),hit0=fnum(hit0),wins=count['correct'],ties=count['tied'],C15=fnum(con),hit15=fnum(hit),change_pp=fnum(float(con-c0)*100),changed_orders=flips,max_residual=fnum(res)))
   if n not in [0,501]:continue
   if method=='H':
    total=0
    for i,j in itertools.combinations(range(len(y)),2):
     if y[i]==y[j]:continue
     a1=sign(oldscore[i]-oldscore[j])*sign(y[i]-y[j]);a2=sign(v[i]-v[j])*sign(y[i]-y[j])
     if a1==a2:continue
     total+=1
     flips_detail.append(dict(system=s,scenario=case,A=r[i]['Состав, ат.%'],B=r[j]['Состав, ат.%'],DA=y[i],DB=y[j],old=fnum(.5*(1+a1)),new=fnum(.5*(1+a2)),delta=fnum(.5*(a2-a1))))
    assert flips==total
    if case in ('ho3','new_structure','tau36'):
     sets={'все': np.full(len(y),True),'без максимума':y!=max(y)}
     if case=='ho3':sets['Ho ≥ 55 ат.%']=x[:,2]>=.55
     for ii,a in enumerate(r):sets['без '+a['Состав, ат.%']]=np.arange(len(r))!=ii
     for title,ind in sets.items():
      out=dict(system=s,scenario=case,selection=title,n=int(ind.sum()))
      for lab,w in [('H',un),('R9',oldscore),('new',v)]:
       yy=y[ind];ww=w[ind];npair1,con1,hit1,count1=ranks(yy,ww)
       out['pairs']=npair1;out[lab]=fnum(con1);out['hit_'+lab]=fnum(hit1)
       out['points_'+lab]=fnum(npair1*con1)
       out['rank_'+lab]=1+int(sum(ww>max(ww[yy==max(yy)])+1e-9))
      diagnostics.append(out)
   for j in range(2):
    centres.append(dict(system=s,scope=scope,scenario=case,method=method,branch=j+1,**{f'{a}{idx+1}':fnum(zv) for a,zs in [('p',h[j]),('b',b[j]),('z',z[j])] for idx,zv in enumerate(zs)}))
   for i,a in enumerate(r):
    profiles.append(dict(obs_id=a['obs_id'],system=s,formula=a['Состав, ат.%'],Dmax=a['Dmax, мм'],scope=scope,scenario=case,method=method,score0=fnum(un[i]),score15=fnum(v[i]),score15_R9=fnum(oldscore[i])))
def compute():
 for scope,o in models.items():
  for s in o['core']:test(scope,s,'core','R9','Замороженный перечень R9')
 def w(case,desc,*a):test('h15','B-Co-W',case,'104, 105',desc,a,('W3CoB6',))
 w('new_structure','Уточнённая структура вместо старого узла','W3CoB3')
 w('analysis','Химический анализ всего образца вместо узла',(45.1,14.4,40.5))
 w('charge','Шихта вместо узла, отрицательный контроль',(47,17,36))
 w('omit','Без спорной фазы')
 w('literature','Формула из сноски, отдельная альтернатива','W7Co3B10')
 def ho(case,desc,a=(),se=()):test('structural','Al-Co-Ho',case,'61',desc,a,(),se)
 ho('ho1','Два новых подтверждённых узла',('Ho10CoAl3','Ho14Co3Al3'))
 ho('ho2','Два новых узла и только стехиометрия Ho6Co2Al',('Ho10CoAl3','Ho14Co3Al3','Ho6Co2Al'))
 seg=(('Ho6Co2Al','Ho6Co2.5Al0.5'),)
 ho('ho3','Фазы 1, 2 и интервал 3 из подписи к рис. 1',('Ho10CoAl3','Ho14Co3Al3'),seg)
 ho('ho4','Фазы 1–3 и отдельная Ho3Co3Al из табл. 1',('Ho10CoAl3','Ho14Co3Al3','Ho3Co3Al'),seg)
 test('structural','Al-Co-Ho','ho5','54','Только 3 экспериментальные EDS-точки из литого образца',((15.65,48.39,35.96),(18.24,41.31,40.45),(13.58,53.49,32.94)))
 for case,ref,l,u in [('ce600','100','CeCu0.4Ga3.6','CeCu1.7Ga2.3'),('ce800','102','CeCu0.2Ga3.8','CeCu1.4Ga2.6')]:
  test('structural','Ce-Cu-Ga',case,ref,'Замена одной координаты CeCu1.5Ga2.5 интервалом, остальные фазы R9 фиксированы',(),('Cu1.5CeGa2.5',),((l,u),))
 for case,pt in [('EDS','CeCu6.83Ga6.06'),('ICP','CeCu6.15Ga6.29')]:
  test('structural','Ce-Cu-Ga',case,'101','Только замена Cu/Ga исходного узла',(pt,),('Cu6.80CeGa6.04',))
 for k in ['2.7','2.67']:
  test('structural','Al-C-La','carbide'+k,'77','Отдельный карбид как дополнительный точечный узел',('La2C'+k,))
 test('structural','Al-C-La','no_La3Al','78','Удаление AlLa3 как температурный контроль, без утверждения изотермы',(),('AlLa3',))
 test('structural','Ca-Mg-Pd','calcium','74','Две границы растворимости по разным фазам',('CaPd1.86','CaPd3.17'))
 for case,desc,add,seg in [('tau3','Центр по заселённости τ3 и состав τ6',('Yb2Cu1.83Mg','Yb9.034CuMg3.966'),()),('tau36','Замыкание 0,1 < x < 0,3 и уточнённая τ6',('Yb9.034CuMg3.966',),(('Yb2Cu1.7Mg','Yb2Cu1.9Mg'),)),('Cu36_39','36–39 ат.% Cu при Yb:Mg = 2:1 и уточнённая τ6',('Yb9.034CuMg3.966',),(((36,64/3,128/3),(39,61/3,122/3)),))]:
  test('partial','Cu-Mg-Yb',case,'21, 51',desc,add,('Yb2Cu2Mg','Yb2Cu0.2Mg0.8'),seg)
 test('partial','Cu-Mg-Yb','epma','21, 51','Альтернативные точки микрозонда № 51',((38.4,19.1,42.5),(6.6,27.2,66.2)),('Yb2Cu2Mg','Yb2Cu0.2Mg0.8'))
 test('partial','Cu-Mg-Yb','all_tau','21, 51','Замена τ3 и τ6 с учётом τ2 и τ4 как отрезков по табл. 1 №21',('Yb9.034CuMg3.966',),('Yb2Cu2Mg','Yb2Cu0.2Mg0.8','Yb0.55Mg0.45Cu2','Yb4CuMg'),(('Yb2Cu1.7Mg','Yb2Cu1.9Mg'),('Yb0.55Mg0.45Cu2','Yb0.37Mg0.63Cu2'),('Yb4CuMg','Yb4Cu0.75Mg1.25')))
 test('partial','Mg-Yb-Zn','wds','52','Дополнительные позиции кубической и Z-фазы по микрозонду',('Zn79Mg6Yb15','Zn67Mg23Yb10'))
 test('partial','Mg-Yb-Zn','wds_meta','52','Контроль с метастабильным квазикристаллом',('Zn79Mg6Yb15','Zn67Mg23Yb10','Zn74Mg12Yb14'))
 dump('Смена_порядка.csv',flips_detail);dump('Устойчивость.csv',diagnostics)
 dump('Сценарии_H15.csv',results);dump('Баллы_H15.csv',profiles);dump('Центры_H15.csv',centres);dump('Номиналы_H15.csv',catalog)
 for i in results:
  if str(i['grid']) in ('0','501') and i['method']=='H':print(i['system'],i['scenario'],i['wins']+.5*i['ties'],i['pairs'],i['hit15'],i['changed_orders'])
if __name__=='__main__':compute()
