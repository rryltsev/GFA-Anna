from main import *
from models import models,reduceT,vals,term,fd,cobalt,calc2
# D1 linkage, no transfer from nonmatching state points
classes=read('class')
for r in b.itertuples():
 u=classes[(classes.system==r.system)&((classes.mixing_enthalpy_exp-r.H).abs()<.0051)&((classes.mixing_enthalpy_our-r.G).abs()<.0051)]
 assert len(u)==1
 for k in ['name','reference_class','reference_acquisition','pair_type','audit_scope']:b.loc[b.idx==r.idx,k]=u.iloc[0][k]
b['rare']=b.pair.str.contains('Sc|Gd|Nd|Sm|Ce')
b['domain']=np.select([b.H<-10,b.H<0,b.H==0,b.H<=10],['H<-10','-10..0','0','0..10'],default='H>10')
b['D_T_minus_temp']=b.D_T-b.temp
b=b.merge(read('Metadata')[['Binary','Ref']].rename(columns={'Binary':'pair','Ref':'D_source'}),how='left',on='pair',validate='m:1')
b['C15']=[cal(comp(r.form),r.temp,cobalt) if r.system=='Co-Zr' else np.nan for r in b.itertuples()]
for name in ['M','G','MD','C','RK']: b['err_'+name]=b[name]-b.H
put(b,'D1_binary')
for k in ['pair_type','reference_class','rare',['pair_type','domain']]:
 for n,s in b.groupby(k):
  compare(str(n),s,['M','MD','G','RK'])
  if len(s.dropna(subset='C')):compare(str(n)+'_common',s.dropna(subset='C'),['M','MD','G','RK','C'])
compare('Co-Zr_15',b[b.system=='Co-Zr'],['M','G','C','RK','C15'])
for src in b.old_ref.unique():compare('exclude_'+str(src),b4[b4.old_ref!=src],['M','G','C','RK','MD'])
put(pd.DataFrame(scores_all),'comparison')
put(pd.DataFrame(pairs,columns='group first second n systems delta_points delta_equal first_better second_better loo_min loo_max ci025 ci975'.split()),'paired')
# D2
def row(x,T,system):
 z=vals(x,T,system);nr,bs,tr,asym=models[system]
 assert abs(z['C2star']-cal(x,T,bs))<1.e-10
 for h in [.2,.1]:z['err_GH_'+str(h)]=fd(x,T,bs,tr,h)-z['C3']
 assert max(abs(z[k]) for k in ['err_GH_0.2','err_GH_0.1'])<1e-5
 if system=='Cu-Ni-Zr':
  z['C3_sign']=z['C3']+2*12.04861*x['Cu']*x['Ni']
  z['C2star_sign']=z['C3_sign']-z['d3']
 if system=='Ni-Sn-Zn':
  z['C3_T']=z['C3']-(x['Ni']*x['Zn']*(x['Ni']-x['Zn'])*1.97211+np.prod(list(x.values()))*x['Zn']*17.82)/1000
  z['C3_x15']=vals({'Ni':.15*(1-x['Zn']),'Sn':.85*(1-x['Zn']),'Zn':x['Zn']},T,system)['C3']
 if system=='Al-Cu-Zr':
  z['C3_1450']=vals(x,1450,system)['C3']
  z['C3_sum']=z['C2star']+np.prod(list(x.values()))*sum(l[0] for l in tr.values())/1000
 if system=='Ag-Cu-Ga':z['C3_noAgCu']=z['C3']-cal(x,T,{'Ag-Cu':bs['Ag-Cu']})
 return z
def check(sys,ls,aa,tr=None):
 maxdiff=0
 for xx in [(1/3,1/3,1/3),(.1,.3,.6),(.05,.86,.09)]+[p for i in [0,.25,.5,.75,1] for p in itertools.permutations((0,i,1-i))]:
  x=dict(zip(sys.split('-'),xx))
  for perm in itertools.permutations(x):
   y={k:x[k] for k in perm}
   for aa0 in [None,aa]:
    maxdiff=max(maxdiff,abs(calc2(x,ls,aa0)-calc2(y,ls,aa0)))
    if tr:maxdiff=max(maxdiff,abs(term(x,tr)-term(y,tr)))
   if min(xx)==0:
    assert not tr or term(x,tr)==0
    maxdiff=max(maxdiff,abs(calc2(x,ls,aa)-calc2(x,ls)))
    if max(xx)==1:assert calc2(x,ls)==0
 assert maxdiff<1.e-10
 return maxdiff
tot=[];diag=[]
for sys,u in t.groupby('system'):
 aa='Al' if sys=='Al-Ni-Zr' else models[sys][3] if sys in models else None
 if aa:
  diag.append([sys,'RK',check(sys,co,aa)])
  if sys in models:
   nr,bs,tr3,aa=models[sys];diag.append([sys,nr,check(sys,reduceT(bs,u.temp.iloc[0]),aa,tr3)])
 for r in u.itertuples():
  x=comp(r.form);T=r.temp
  rec=dict(idx=r.idx,asym=aa)
  if aa:
   rec.update(RK_Toop=calc2(x,co,aa))
   if sys in models:rec.update(row(x,T,sys))
   if np.isfinite(r.C):
    rec['C_Toop']=calc2(x,reduceT(base,T),aa)
    if sys in models:rec['d2']=rec['C2star']-r.C
  tot.append(rec)
put(pd.DataFrame(diag,columns=['system','model','max_permutation_or_edge_diff']),'checks')
v=t.merge(pd.DataFrame(tot),on='idx',validate='1:1')
v['cut']=np.where(v.system=='Al-Cu-Zr',np.where(v.idx<540,'Zr','Al'),'')
for name in ['M','G','C','RK','C2star','C3','C2Toop','C3_sign']: v['err_'+name]=v[name]-v.H
put(v,'D2_ternary')
xt=[]
def summarize(s,lst,code):
 if len(s)==0:return
 for m in lst:
  if m in s and s[m].notna().all():
   z=scores(s,'H',[m],code)[0]
   z.update(d3avg=s.d3.mean(),d3min=s.d3.min(),d3max=s.d3.max())
   if 'd2' in s:z['d2avg']=s.d2.mean()
   if 'C2star' in s and s.C2star.notna().all():z['n_better3']=int(((s.C3-s.H).abs()<(s.C2star-s.H).abs()).sum())
   xt.append(z)
for sys,s in v.groupby('system'):
 mods=['M','G','RK','C','C2star','C3','C2Toop','RK_Toop','C_Toop','C3_sign','C2star_sign','C3_T','C3_x15','C3_1450','C3_sum','C3_noAgCu']
 for k,zs in [('all',s),('center',s[s.d_inf<=.05]),('nearest',s.loc[[s.d_inf.idxmin()]])]:
  summarize(zs,mods,sys+'_'+k)
 if sys=='Al-Cu-Zr':
  for cut,y in s.groupby('cut'):summarize(y,mods,sys+'_'+cut)
for i,r in ap.iterrows():
 x={k:r[k] for k in ['Al','Cu','Zr']};u=r.x_print
 y={'Al':.55*(1-u),'Cu':.45*(1-u),'Zr':u} if r.table==3 else {'Al':u,'Cu':.46*(1-u),'Zr':.54*(1-u)}
 for name,xx in [('',x),('_nominal',y)]:
  for k0,f0 in row(xx,1485,'Al-Cu-Zr').items():ap.loc[i,k0+name]=f0
  ap.loc[i,'d2'+name]=ap.loc[i,'C2star'+name]-ap.loc[i,'C2'+name]
ap['system']='Al-Cu-Zr'
put(ap,'W1998_full')
for label,s in [('accepted',ap[ap.use]),('near',ap[ap.use&(ap.d_inf<=.05)]),('near_nominal_all',ap[(ap.d_nominal<=.05)]),('all_no_ends',ap[ap.x_print>0])]:
 for k,ss in [('both',s),*list(s.groupby('table'))]:
  summarize(ss,['C2','RK','C2star','C3','C2Toop','C3_1450','C2_nominal','RK_nominal','C2star_nominal','C3_nominal'],'W_'+label+'_'+str(k))
put(pd.DataFrame(xt),'D2_scores')
fig=[]
for section,x0,values in [('11a',44,[-39.6,-40.2,-37.95,-33.15,-26.3,-17.85]),('11b',596,[-37.8,-41.2,-41.2,-37.65,-30.95,-21.4])]:
 for u,hh in zip([.3,.4,.5,.6,.7,.8],values):
  x={'Al':.55*(1-u),'Cu':.45*(1-u),'Zr':u} if section=='11a' else {'Al':u,'Cu':.46*(1-u),'Zr':.54*(1-u)}
  r=row(x,1485,'Al-Cu-Zr');fig.append(dict(figure=section,curve=3,coordinate=u,**x,read_H=hh,C3=r['C3'],diff=r['C3']-hh,diff_sum=r['C3_sum']-hh))
put(pd.DataFrame(fig),'Zhou2017_fig11')
print('Fig11 max diff',max(abs(pd.DataFrame(fig)['diff'])))
print(pd.DataFrame(xt).loc[lambda x:x.group.isin(['W_near_both','W_accepted_both','Al-Cu-Zr_center','Al-Cu-Zr_all','Cu-Ni-Zr_all','Ag-Cu-Ga_all','Ni-Sn-Zn_all'])].pivot(index='group',columns='method',values='mae').T.round(2).to_string())
from primary_runs import build,link,ns
w=build();links=link(w);assert len(links)==138 and (links.match_count==1).all() and not links[['run','step']].duplicated().any()
links['review']=np.select([links.sign_issue,links.idx.isin([564,656]),links.run==5],['sign','binary','charge_run5'],default='check_composition')
put(links,'W2000_link138')
w=w.merge(links[['source','run','step','idx']],on=['source','run','step'],how='left')
for i,r in w.iterrows():
 for side in ['mid','end']:
  x={k:r[k+'_'+side] for k in r.system.split('-')}
  rs={'C':cal(x,r['T'],base),'RK':R(x)}
  if r.source=='W2000':
   a0=row(x,r['T'],r.system);rs.update({k:a0[k] for k in ['C2star','C3','C3_sign','C2Toop','d3']})
  for k,num in rs.items():w.loc[i,k+'_'+side]=num
put(w,'W1999_W2000')
allprim=[]
for key0,sub in w[w.eligible].groupby('source'):
 lst=['C','RK']+(['C2star','C3','C3_sign','C2Toop'] if key0=='W2000' else [])
 for name,t0 in [('full',sub),*list(sub.groupby('run')),('without5',sub[sub.run!=5]),('matched',sub[sub.idx.notna()]),('matched_without5',sub[(sub.idx.notna())&(sub.run!=5)])]:
  if len(t0):allprim+=scores(t0,'H',[k+'_'+s0 for k in lst for s0 in ['mid','end']],key0+'_'+str(name))
ni=ns();assert ni.dxZn.abs().max()<.000051 and len(ni)==98
for i,r in ni.iterrows():
 x={k:r[k] for k in ['Ni','Sn','Zn']};m0=row(x,1073,'Ni-Sn-Zn')
 for key0 in ['C2star','C3','C3_T','C2Toop','d3']:ni.loc[i,key0]=m0[key0]
 ni.loc[i,'RK']=R(x)
put(ni,'P2014_full')
for name,s0 in [('all',ni),('A',ni[ni.series.str.startswith('A')]),('B',ni[ni.series.str.startswith('B')]),*list(ni.groupby('series'))]:
 allprim+=scores(s0,'H',['RK','C2star','C3','C3_T','C2Toop'],'P2014_'+name)
put(pd.DataFrame(allprim),'primary_scores')
print('primary')
print(pd.DataFrame(allprim).loc[lambda x:x.group.isin(['W1999_full','W2000_full','W2000_matched','W2000_matched_without5','P2014_B','P2014_A'])].pivot(index='group',columns='method',values='mae').T.round(3).to_string())
parts=[]
for a0,title in [(v.dropna(subset='C3'),'appendix'),(ap[ap.use],'W1998'),(ni,'P2014')]:
 for rid,r in a0.iterrows():
  ix=(int(r.idx) if title=='appendix' else f'{r.table}-{r.series}-{r.step}' if title=='W1998' else f'{r.series}-{rid+1}')
  u,z1,z2=r.RK-r.C2star,r.C2star-r.C3,r.C3-r.H
  assert abs(u+z1+z2-r.RK+r.H)<1e-10
  parts.append([title,r.system,ix,r.H,r.RK-r.H,u,z1,z2])
put(pd.DataFrame(parts,columns='source system id H e_RK RK_minus_C2star C2star_minus_C3 C3_minus_H'.split()),'D2_decomposition')
alt=[]
for k,bs0 in coeff.query("role=='alt'").groupby('system'):
 s=b[b.system==k].copy();u={k:bs0.sort_values('k')[['a','b','c','d','e']].values}
 s['Calt']=[cal(comp(r.form),r.temp,u) for r in s.itertuples()]
 assert np.isclose(s.Calt.to_numpy(),B.loc[(B['role']=='alt') & (B['system']==k)].sort_values('idx').H_CALPHAD.to_numpy()).all()
 alt+=scores(s,'H',['C','Calt'],k)
put(pd.DataFrame(alt),'binary_alternatives')
p0=[]
for nm,s in [('binary',b),('ternary',v)]:
 for m1,m2 in itertools.combinations(['G','M','RK','C','C2star','C3','MD'],2):
  if m1 not in s or m2 not in s:continue
  z=s.dropna(subset=[m1,m2])
  for row0 in z.to_dict('records'):p0.append([nm,row0['idx'],row0['system'],row0['old_ref'],m1,m2,abs(row0[m1]-row0['H'])-abs(row0[m2]-row0['H'])])
put(pd.DataFrame(p0,columns='block idx system ref first second delta'.split()),'D3_paired')
put(pd.DataFrame([
 ['Д1','Расхождения двух вариантов Миедемы','Deffrennes 2024, табл. 1 и Predictions','Установлено на 83 узлах, причины не установлены','Сверить исходный код и коэффициенты главы, чистые фазы и единицы'],
 ['Д2','Единый отрицательный знак ошибки для всех тройных систем','Deffrennes 2024, рис. 7 и S5','Отклонить универсальную формулировку','Проверить по разрезам при одной температуре'],
 ['Д2','Дополнительная экзотермичность Al–Cu–Zr как открытие','S. H. Zhou и др. 1999, рис. 3','Эффект известен','Оставить количественное разделение вкладов конкретных моделей'],
 ['Д3','Превосходство GRACE для энтальпий расплавов','Данные главы и FM16','Не доказано','Согласовать составы и режимы. Учесть цену и независимость'],
 ['Д4','Выбор модели H улучшает предсказание GFA','Глава 2, протокол А11','Не проверено','Фиксировать сетку и критерий. Проверять Жаккар и независимые данные']
],columns=['stage','claim','comparison','status','action']),'D4_claims')
def WS(x,T):
 return x*(1-x)*(-130-7.45e4/T-3.89e7/T**2-464*x+6.43e4*x/T+1769*x*x-2047*x**3+811*x**4)
s=b[b.system=='Ni-Zr'].copy();s['WS']=WS(s.xB,s.temp);s['diff_WS']=s.WS-s.H
assert abs(s.diff_WS).max()<.005
put(s,'NiZr1873')
s=read('NiZr1565');s['system']='Ni-Zr';s['T']=1565;s['WS']=WS(s.xZr,1565)
s['RK']=[R({'Ni':1-x,'Zr':x}) for x in s.xZr]
for role in ['main','alt']:
 ls={'Ni-Zr':coeff.loc[(coeff['system']=='Ni-Zr') & (coeff['role']==role)].sort_values('k')[['a','b','c','d','e']].values}
 s[role]=[cal({'Ni':1-x,'Zr':x},1565,ls) for x in s.xZr]
put(s,'NiZr1565')
put(pd.DataFrame(scores(s[~s.multiphase],'H',['WS','main','alt','RK'],'NiZr1565')),'NiZr1565_scores')
