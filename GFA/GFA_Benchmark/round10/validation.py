from calc import *
from gfa_bench.predict import tables
from branch_H.method.hphase import predict_h_phase
from collections import Counter
def report_ce():
 # №108 Table 1, №97 Table I. x, Tg Tx Tm Tl, ΔTx Dc rho Vm. Reread from image.
 first=[[4,350,395,638,703,45,3,6.958,16.87],[6,352,399,641,701,47,10,6.972,16.86],[8,359,419,639,693,60,10,6.990,16.83],[10,367,425,642,685,58,10,6.986,16.86],[11,375,422,642,684,47,8,6.949,16.96],[12,386,418,649,681,32,8,6.960,16.94],[13,381,419,646,681,38,3,6.923,17.04],[15,389,417,648,666,28,2,6.884,17.15]]
 second=[[4,360,396,709,36,3],[6,362,418,696,56,10],[10,365,441,681,76,10],[12,387,428,664,41,8],[15,394,428,664,34,3]]
 a={r['Состав, ат.%']:r for r in D if r['Система']=='Ce-Cu-Ga'}
 cc=[]
 for x,t,u,m,l,delta,d,rho,vm in first:
  f=f'Ce70Ga{x}Cu{30-x}'
  assert u-t==delta and d==number(a[f]['Dmax, мм'])
  v=dict(formula=f,obs_id=a[f]['obs_id'],pdf='108, PDF 3, Table 1',Tg10=t,Tx10=u,Tm10=m,Tl10=l,delta10=delta,Dc_mm=d,rho_g_cm3=fnum(rho),Vm_cm3_mol=fnum(vm),bracket_mm={4:'[3,4)',6:'[10,14)',8:'[10,14)',10:'[10,14)',11:'≥8',12:'≥8',13:'≥3',15:'[2,3)'}[x],source2='',Tg20='',Tx20='',Tl20='',delta20='',Dc_97_mm='',dTg='',dTx='',dDc='')
  for x2,t2,u2,l2,dt2,d2 in second:
   if x==x2:
    assert u2-t2==dt2
    v.update(source2='97, PDF 4, Table I, ref. 17 = 108',Tg20=t2,Tx20=u2,Tl20=l2,delta20=dt2,Dc_97_mm=d2,dTg=t2-t,dTx=u2-u,dDc=d2-d)
  cc.append(v)
 dump('Ce_сверка.csv',cc)
 purity=[96.15,97.52,98.13,98.51,98.62,98.79,98.87,99.04,99.27,99.43,99.87]
 diam=[20,20,1.5,10,1,10,2,2,6,3,1];oxygen=[1.01,1.29,None,None,.68,.84,None,None,None,1.22,1.09]
 fail=[None,None,2,12,1.5,12,3,3,8,4,1.5]
 dump('Ce_партии.csv',[dict(sample=i+1,nominal='Ce70Ga8Cu22',Ce_XRF_wt=fnum(v),O_XPS_wt=fnum(oxygen[i])if oxygen[i] else '',type='нижняя граница' if i<2 else 'число',Dc_mm=fnum(diam[i]),fail_mm=fnum(fail[i]) if fail[i]else'',ref='82, PDF 2–3 Table 1 Fig. 1, PDF 5 Table 2') for i,v in enumerate(purity)])
def metrics():
 assert len(D)==len(base)==120 and len(R)==9
 result=[]; allr=[]
 for s in R:
  rr,x,y=calc_data(s);m=next(ms['core'][s]for ms in models.values() if s in ms['core'])
  assert len(set(map(tuple,x)))==len(y)>=5 and (x>0).all()
  for method in ('W','negP','H','RF','HE'):
   if method=='HE':v=score(x,m['centres']['HE'])
   else:v=np.array([float(base[i['obs_id']][method]) for i in rr])
   if method in ['H','W']:assert np.max(abs(v-score(x,m['centres'][method])))<1e-7
   for branch in (['основной','3 мм при 15 ат.% Ga'] if s=='Ce-Cu-Ga' else ['основной']):
    yd=y.copy()
    if branch!='основной':yd[[i for i,u in enumerate(rr)if u['Состав, ат.%']=='Ce70Ga15Cu15']]=3
    pairs,c,h,cnt=ranks(yd,v)
    nm=method.replace('negP','−P')
    if branch=='основной' and method!='HE':
     assert abs(float(c)-number(R[s][f'C({nm})']))<1e-6 and abs(float(h)-number(R[s][f'Hit@2({nm})']))<1e-6 and pairs==int(R[s]['Пар'])
    allr.append((s,nm,branch,pairs,c,h))
    result.append(dict(system=s,method=nm,variant=branch,n=len(yd),pairs=pairs,correct=cnt['correct'],ties=cnt['tied'],C=fnum(c),hit=fnum(h)))
 for branch in ['основной','3 мм при 15 ат.% Ga']:
  for nm in ['W','−P','H','RF','HE']:
   v=[r for r in allr if r[1]==nm and (r[2]==branch if r[0]=='Ce-Cu-Ga' else True)]
   assert len(v)==9
   result.append(dict(system='среднее 9',method=nm,variant=branch,n=120,pairs=sum(x[3]for x in v),correct='',ties='',C=fnum(mean(x[4]for x in v)),hit=fnum(mean(x[5]for x in v))))
 dump('Метрики.csv',result)
def gd():
 r,h=tables();s='Al-Fe-Gd';model=predict_h_phase(s.split('-'),r,h)
 phases='Al Fe Gd AlFe3 AlFe Al2Fe Al5Fe2 Al13Fe4 Al3Gd AlGd Al2Gd3 AlGd2 Fe3Gd Al10Fe2Gd'.split()
 seg=[('Al2Gd','Al1.1Fe0.9Gd'),('Fe2Gd','Fe1.65Al0.35Gd'),('Fe17Gd2','Fe8.5Al8.5Gd2'),('Al8Fe4Gd','Al6Fe6Gd'),('Al1.049Fe0.951Gd','Al0.755Fe1.245Gd')]
 dump('Al_Fe_Gd_773K.csv',[dict(system=s,formula=a,upper=b,source='66, PDF 5, Fig. 7 & Conclusion',role='отрезок' if b else ('компонент' if a in s.split('-') else 'номинал'))for a,b in [(i,'')for i in phases]+seg])
 rr=[v for v in rows('round8/Резерв.csv')if v['Система']==s]
 x=np.array([position(s,v['Состав, ат.%'])for v in rr]);y=[number(v['Численный Dmax, мм'])for v in rr];assert y==[2,1,1]
 report=[]
 for n in [2,11,101,501]:
  p=np.array([position(s,l)for l in phases]+[pt for a,b in seg for pt in np.linspace(position(s,a),position(s,b),n)])
  for method in ['H','HE']:
   u=np.array(model['centres'][method]);z,b,res=run(u,np.array(model['radii']),p)
   for name,v in [(method,score(x,u)),(method+'15',score(x,z))]:
    npair,c,hit,t=ranks(y,v)
    for j,a in enumerate(rr):
     report.append(dict(grid=n,method=name,formula=a['Состав, ат.%'],Dc_mm=y[j],score=fnum(v[j]),pairs=npair,C=fnum(c),hit=fnum(hit),purpose='вне основной выборки'))
 dump('Al_Fe_Gd_диагностика.csv',report)
 print([(x['method'],x['score'],x['C'],x['hit']) for x in report[-12:]])
if __name__=='__main__':
 report_ce();metrics();gd()
