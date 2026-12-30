"""Join strictly by experimental ID and temperature. Keep phase results, action recommendations and data from Appendix A separate."""
from pathlib import Path
import numpy as np,csv,collections
from database import root,read,save,out
labels={'LIQUID':'L','FCC_A1':'ГЦК','BCC_A2':'ОЦК','HCP_A3':'ГПУ','NI5ZR_C15B':'Ni₅Zr','CU9ZR2_C15B':'Cu₉Zr₂','CU8ZR3':'Cu₈Zr₃','CU51ZR14':'Cu₅₁Zr₁₄','CUNI10ZR7':'(Cu,Ni)₁₀Zr₇','NI7ZR2':'Ni₇Zr₂','NI21ZR8':'Ni₂₁Zr₈'}
def short(raw):return ' + '.join(labels.get(n,n) for n in raw.split('+'))
def dt(file):return {v['code']:v for v in read(file)}
def F(k,n=8):return round(float(k),n)
def level(ph):
 if ph=='LIQUID':return 'L'
 if ph=='LIQUID+LIQUID':return 'L1+L2'
 return 'L+S' if 'LIQUID' in ph else 'S'
def builddata():
 inp=read('input/CN_119.csv')
 thr={(r['code'],int(r['T_K'])):r for r in read('results/thermo.csv')}
 tl=dt('results/liquidus.csv')
 eq={(r['code'],m,r['mode'],r['temp']):r for m in 'APXBR' for r in read('results/eq_'+m+'.csv')}
 data=[]
 dup=collections.defaultdict(list)
 for r in inp:dup[tuple(r['archive_'+k]for k in ['Cu','Ni','Zr'])].append(r['id_A'])
 for r in inp:
  k=r['code'];T=int(r['T_K']);t=thr[k,T];y=tl[k]
  assert float(r['Hexp'])==float(t['Hexp']) and int(y['T_K'])==T
  def q(m='A',mode='nom',temp='run'):return eq[k,m,mode,str(temp)]
  def L(*args):return F(q(*args)['liquid'])
  def C(*args):return level(q(*args)['phases'])
  main=q();state=C();st=C('A','nom',1565)
  dims={'опыт':state,'1565 К':st,'1560 К':C('A','nom',1560),'1570 К':C('A','nom',1570),'средняя ванна':C('A','bath'),'сетка 800':C('A','cell'),'архив':C('A','archive',1568),'округление подрешёток':C('R')}
  diff=[key for key,v in dims.items() if v!=state]
  ll=t['liquid_only']!='LIQUID'
  ne=float(t['Hess_min'])<0
  if all(x=='L'for x in dims.values()):tag='L';why='Однородная жидкость во всех проверках рабочей версии. Включить в первое сравнение.'
  elif 'L'in dims.values():tag='E';why='Вывод об однофазности меняется. Проверить состав и температуру вблизи ликвидуса.'
  elif ne:tag='U';why='Кривизна энергии жидкости отрицательна по одному направлению. Проверить концентрационные флуктуации и кристаллизацию.'
  elif ll:tag='D';why='При подавлении кристаллов модель предсказывает две жидкости. Проверить однородность траектории.'
  else:tag='M';why='Равновесие содержит кристаллы. При их подавлении модель даёт однородную жидкость. Анализировать переохлаждение отдельно.'
  ret={'B':'Повтор при 1566 К','C':'Контроль округления','D':'Сверка архива'}
  meta='Спинодаль' if ne else 'L₁ + L₂' if ll else 'L'
  others=[h for h in dup[tuple(r['archive_'+v] for v in ['Cu','Ni','Zr'])] if h!=r['id_A']]
  if ne:assert ll
  u=dict(code=k,id_A=int(r['id_A']),series=int(r['series']),step=int(r['step']),T_K=T,q=float(r['q']),**{f'x{a}':float(r['x'+a])for a in ['Cu','Ni','Zr']},
    Hexp=float(r['Hexp']),class_run=state,phases_run=short(main['phases']),fL=L(),class_1565=st,phases_1565=short(q('A','nom',1565)['phases']),fL_1565=L('A','nom',1565),Tliq_K=F(y['Tliq_K'],2),T_minus_Tliq=F(T-float(y['Tliq_K']),2),first_solid=short(y['below'].replace('LIQUID+','')),group=tag,reason=why,changed=' / '.join(diff),meta=meta,
    Ghom_minus_Geq=round(max(0,float(t['gap_G'])),5),TPD_solid=F(t['TPD_solid'],3),eig_min=F(t['Hess_min'],4),Ghom_minus_Gliq=round(max(0,float(t['gap_G_L'])),5),
    H_calc_A=F(t['H_A']),H_A_1565=F(thr[k,1565]['H_A']),H_binary=F(t['H_binary']),H_ternary=F(t['H_ternary']),H_calc_P=F(t['H_P']),H_Miedema_app=float(r['Miedema_A']),H_GRACE_app=float(r['GRACE_A']),A_minus_exp=F(float(t['H_A'])-float(r['Hexp'])),
    fL_1560=L('A','nom',1560),fL_1570=L('A','nom',1570),**{'bath_'+a:float(r['bath_'+a])for a in ['Cu','Ni','Zr']},fL_bath=L('A','bath'),fL_cell=L('A','cell'),fL_archive=L('A','archive',1568),fL_end=L('A','end'),stage=r['action'],MD_action=ret[r['action']],archive_T=int(r['T_MD']),**{p+a:int(r[p+a]) for p in ['N_','archive_']for a in ['Cu','Ni','Zr']},also_id=','.join(others),archive_file=r['MD_file'],**{m+'_phases':short(q(m)['phases'])for m in 'PXBR'},**{m+'_fL':L(m)for m in 'PXBR'})
  for i in range(1,4):
   u['phase'+str(i)]=short(main.get('phase'+str(i))or '')
   u['amount'+str(i)]=F(main.get('amount'+str(i))or 0)
   for a in ['Cu','Ni','Zr']:
    n=f'p{i}_x{a}';u[n]=F(main[n])if main.get(n)else ''
  data.append(u)
 save('CuNiZr_119.csv',data)
 for lab,f in [('first_L',lambda r:r['group']=='L'),('boundary',lambda r:r['group']=='E'),('supercooled',lambda r:r['group']=='M'),('liquid_split',lambda r:r['group']in 'DU'),('MD_repeat',lambda r:r['stage']=='B'),('MD_rounding',lambda r:r['stage']=='C'),('MD_archive',lambda r:r['stage']=='D')]:
  sl=[r for r in data if f(r)];save(lab+'_'+str(len(sl))+'.csv',sl)
 stat=[]
 for name,sub in [('all',data),('Tmatched88',[r for r in data if r['stage']=='D'])]+[(k,[r for r in data if r['group']==k])for k in 'LEMDU']+[(f'run{i}',[r for r in data if r['series']==i])for i in range(1,5)]+[(f'q{a}',[r for r in data if r['q']==a])for a in [.64,.36]]+[(f'eq_{j}',[r for r in data if r['class_run']==j])for j in ['L','L+S','S']]:
  for field in ['H_calc_A','H_A_1565','H_binary','H_calc_P','H_Miedema_app','H_GRACE_app']:
   e=np.array([r[field]-r['Hexp']for r in sub])
   stat.append(dict(group=name,method=field,N=len(sub),MAE=np.mean(abs(e)),RMSE=np.sqrt(np.mean(e*e)),bias=np.mean(e),max_abs=np.max(abs(e))))
 save('statistics.csv',stat)
 print('group',collections.Counter(r['group'] for r in data),'by run',collections.Counter((r['series'],r['group']) for r in data))
 print('boundary',[(r['code'],r['id_A'],r['class_run'],r['Tliq_K'],r['changed'])for r in data if r['group']=='E'])
 print('mixed',collections.Counter((r['group'],r['stage'])for r in data),'n',len(data))
 return data
if __name__=='__main__':builddata()
