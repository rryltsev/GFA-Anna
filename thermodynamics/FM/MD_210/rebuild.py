"""Пересчёт таблиц для приложения А. Python 3.10+, только стандартная библиотека."""
from pathlib import Path
import json,csv,math,statistics,itertools,collections,sys
root=Path(__file__).resolve().parent
dst=root/'tables'
dst.mkdir(exist_ok=True)
def data(name):return json.loads((root/'input'/(name+'.json')).read_text(encoding='utf-8'))
def incsv(name):
 with (root/'input'/name).open(encoding='utf-8') as f:return list(csv.DictReader(f))
def save(name,items):
 with (dst/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as fp:
  w=csv.DictWriter(fp,list(dict.fromkeys(k for x in items for k in x)))
  w.writeheader();w.writerows(items)
def pct(x):return round(100*x,8)
def fr(t):return [round(i/sum(t),12) for i in t]
def fmt(t):return ' / '.join(map(str,t))
def form(t,e):
 return '  '.join(f"{j} {k:.6f}"for j,k in zip([e,'Ni','Zr'],t))
def counts(x,prec=False):
 a,b=[round((round(t,4)if prec else t)*800)for t in x[:2]]
 return [a,b,800-a-b]
def delta(t,u):return max(abs(x-y)for x,y in zip(t,u))
def dot(n,h):return sum(i*j for i,j in zip(n,h))/sum(n)
def recover(v):
 # Проверка уникальности весов вычитания чистых компонентов на сетке с общим знаменателем 800.
 h=v['h'];y=v['H']-v['G'];options=[]
 for a in range(801):
  b=round((800*(y-h[2])-(h[0]-h[2])*a)/(h[1]-h[2]))
  n=[a,b,800-a-b]
  if min(n)>=0 and abs(dot(n,h)-y)<1e-8:options.append(n)
 assert len(options)==1 and options[0]==counts(v['nom'])
 return options[0]
def samephase(e,q,x):
 if e=='Cu':return True
 if q==.64:return x<=.08 or .28<=x<=.54 or x>=.66
 return x<=.29 or x>=.81
old=data('old'); previous=data('previous')
cache={};audit=[]
for v in old:
 n=recover(v);cache[v['row']]=n
 a=v['H']-dot(n,v['h'])
 b=v['H']-sum(y*z for y,z in zip(v['nom'],v['h']))
 audit.append(dict(row=v['row'],system=v['system'],T_file=v['temp'],old_form=v['form'],n1=n[0],n2=n[1],n3=n[2],kJmol_alloy=v['H'],ref1=v['h'][0],ref2=v['h'][1],ref3=v['h'][2],Hmix_saved=v['G'],Hmix_rebuilt=a,abs_err=abs(v['G']-a),Hmix_nominal=b,nom_minus_saved=b-v['G'],traj=v['traj'],frames=v['nframes']))
assert len(cache)==214
save('old_GRACE_214',audit)
prev={t['id']:t for t in previous if t['priority'].startswith('5')}
g={r['code']:r for r in incsv('figure_210.csv')}
queue=[];cal=[];metrics=[];extras=[];coords=[]
labels={'A':'A · Новый состав','B':'B · При 1566 К','C':'C · Контроль округления','D':'D · Проверить архив','H':'H · Проверить фазу'}
why={'A':'Для табличной точки нет совпадения на сетке 800 при 1565 К. Старый номер указан только для поиска ближайшего состава.',
'B':'Численные доли совпадают. Требуется 1566 К по табл. V, опыт 4. Архивный расчёт выполнен при задании 1568 К.',
'C':'Округление до 4 знаков перед переводом в атомы даёт прежний состав. В отдельном контроле использованы доли разреза без промежуточного округления.',
'D':'Совпали численные доли и заданная T. Сверить траекторию и протокол. Сопоставить с табличной ΔH этой строки.',
'H':'В таблице есть ΔH без флага a. Состав за границей однородности по § 3.1. До фазовой проверки в расчёт и метрики не включать.'}
for r in data('additions'):
 e=r['base'];run=r['run'];s=r['step'];x=r['x'];T=r['T'];code=r['code'];ID=r['id']
 if s==1:
  bath=[r[k] for k in ['n0_A','n0_Ni','n0_Zr']];last=None
 else:assert last['run']==run and last['base']==e and last['step']==s-1
 N=sum(bath);xb=fr(bath);bath[[e,'Ni','Zr'].index(r['add'])]+=r['amount']
 xe=fr(bath);xm=[(a+b)/2 for a,b in zip(xb,xe)]
 bal=None;res=None
 if r['focus'] and last and last['focus']:
  bal=(N*last['H']+r['amount']*r['ph'])/sum(bath);res=bal-r['H']
 z=dict(code=code,id=ID,focus=int(r['focus']),base=e,run=run,step=s,add=r['add'],dn_mmol=r['amount'],N_before_mmol=round(N,6),N_after_mmol=round(sum(bath),6),T_K=T,flag_a=int(r['flag']),partial_kJmol=r['ph'],H_kJ_mol=r['H'],x_print=x,
        H_if_cumulative=bal,balance_minus_tab=res,mid_err_atpct=pct(abs(xm[0]-x)),end_err_atpct=pct(abs(xe[0]-x)))
 for k,t in [('before',xb),('mid',xm),('end',xe)]:
  for j,u in enumerate(t,1):z[f'{k}_x{j}']=round(u,10)
 cal.append(z);last=r
 if not r['focus']:continue
 assert abs(x-xm[0])<abs(x-xe[0]) and not r['flag'] and r['H'] is not None
 oldrow=prev[ID];sysname=oldrow['system']
 assert oldrow['T_K']==T and oldrow['H_kJ_mol']==r['H'] and all(abs(oldrow[f'x{j}']-u)<1e-9 for j,u in enumerate(xm,1))
 q=.64 if run<=3 else .36
 xt=[x,round(q*(1-x),6),round((1-q)*(1-x),6)]
 assert abs(sum(xt)-1)<1e-10
 n=counts(xt);n4=counts(xt,True);group=[v for v in old if v['system']==sysname]
 v=min(group,key=lambda v:delta(xt,v['nom'])) if e=='Al' else next(v for v in group if v['row']==int(ID))
 b=cache[v['row']]
 eq=[v0['row']for v0 in group if cache[v0['row']]==n]
 assert bool(eq)==(b==n)
 if not samephase(e,q,x):k='H'
 elif n!=b and b==n4:k='C'
 elif n!=b:k='A'
 elif T!=v['temp']:k='B'
 else:k='D'
 assert samephase(e,q,n[0]/800)==samephase(e,q,x)
 p=labels[k]; nstr=fmt(n);Tb=v['temp'];rel='Строка А' if e=='Cu' else 'Совпадение долей' if eq else 'Ближайшая по составу'
 note=why[k]
 if k=='H' and x in [.2753,.8093,.2924]:note+=' Возможно округление границы до сотых.'
 if k=='D' and e=='Al':note+=' Номер относится к старой МД. Предыдущее экспериментальное значение из оцифровки заменить.'
 entry=dict(id=ID,system=sysname,code=code,priority=p,T_K=T,el1=e,x1=xt[0],el2='Ni',x2=xt[1],el3='Zr',x3=xt[2],n1=n[0],n2=n[1],n3=n[2],
   H_kJ_mol=r['H'],x=form(xt,e),n800=nstr,cell_x=form(fr(n),e),err_cell=pct(delta(fr(n),xt)),q=q,near=v['row'],rel=rel,old_n=fmt(b),dn=delta(n,b),T_file=Tb,
   old_x=v['form'],old_dx=pct(delta(xt,v['nom'])),n4=fmt(n4),matches=', '.join(map(str,eq)),file_old=v['traj'],traj_old=v['mdkey'],nframes=v['nframes'],why=note,
   source=oldrow['source'],location=oldrow['location'],citation=oldrow['citation'],url=oldrow['url'],kind='Таблица опыта',MD=p,
   before_x1=z['before_x1'],mid_x1=z['mid_x1'],end_x1=z['end_x1'],mid_all=form(xm,e),alternative=form(xe,e),run=run,step=s,add=r['add'],dn_mmol=r['amount'],N_before_mmol=z['N_before_mmol'],mid_err=z['mid_err_atpct'],end_err=z['end_err_atpct'],parent=oldrow['parent'])
 if e=='Cu':entry.update({k0:oldrow[k0]for k0 in ['row','form_A','T_A','H_A','M_A','G_A','ref_A','T_record']})
 queue.append(entry)
 metrics.append(dict(z,system=sysname,q=q,Ni_section=xt[1],Zr_section=xt[2],diff_bath_section_atpct=pct(delta(xt,xm)),**{j:float(u)for j,u in g[code].items()if j!='code'}))
 coords.append(dict(id=ID,code=code,system=sysname,run=run,step=s,T_K=T,x1=xt[0],x2=xt[1],x3=xt[2],H_kJ_mol=r['H'],priority=p,Ni_fraction_NiZr=q,base=e,location=entry['location'],url=entry['url']))
assert len(cal)==300 and len(queue)==len(prev)==210
assert collections.Counter(v['priority'][0]for v in queue)==dict(A=74,B=29,C=2,D=98,H=7)
def take(keys):
 return [v for c in keys for v in queue if v['priority'][0]==c]
def states(vs):
 return {(v['system'],v['T_K'],v['n800'])for v in vs}
assert len(states(queue))==207 and len(states(take('ABC')))==105 and len(states(take('D')))==95
for t in queue:
 t['pair']=', '.join(u['id']for u in queue if (u['system'],u['T_K'],u['n800'])==(t['system'],t['T_K'],t['n800']) and u['id']!=t['id'])
block={t['id']:t for t in queue}
allmd=[block[t['id']] if t['priority'].startswith('5') else t for t in previous]
assert len(allmd)==521 and sum(t['priority'].startswith('5')for t in allmd)==0
pure=[]
for u in data('pure'):
 e=u['e'];T=u['T'];found=bool(u['traj'])
 pure.append(dict(system=e,T_K=T,status='Проверить архив' if found else 'Рассчитать',main_n=sum(e in [v['el1'],'Ni','Zr']and T==v['T_K']for v in take('AB')),file_old=u['traj'],
    note='Проверить жидкую фазу и параметры. Для всех сплавов использовать те же условия и версию GRACE.' if found else 'В журналах при 1566 К записи нет. Требуется жидкий эталон для 29 строк опыта 4.'))
assert sum(not u['file_old']for u in pure)==3
for r in incsv('markers_8.csv'):
 t=next(t for t in metrics if t['code']==r['code'])
 extras.append(dict(code=r['code'],id=t['id'],H_kJ_mol=t['H_kJ_mol'],x_tab=t['x_print'],x_mid=t['mid_x1'],x_end=t['end_x1'],**{k:float(v)for k,v in r.items()if k!='code'}))
 assert abs(float(r['x_marker'])-t['x_print'])<abs(float(r['x_marker'])-t['end_x1'])
def agg(arr,keys):
 return {i:statistics.mean(t[i]for t in arr)for i in keys}
stats=[]
for e in ['Al','Cu','all']:
 rows=[u for u in metrics if u['base']==e or e=='all']
 for run in [0]+(sorted({u['run']for u in rows}) if e!='all' else []):
  sub=[u for u in rows if run in (0,u['run'])]
  b=[abs(t['balance_minus_tab'])for t in sub if t['balance_minus_tab']is not None]
  stats.append(dict(base=e,run=run,n=len(sub),**agg(sub,['mid_err_atpct','end_err_atpct','print_black','end_black','mid_black','before_black','diff_bath_section_atpct']),max_mid_atpct=max(t['mid_err_atpct']for t in sub),min_end_atpct=min(t['end_err_atpct'] for t in sub),pairs=len(b),MAE_balance=statistics.mean(b),n_gt_0p1=sum(t>.10000001 for t in b)))
for i,j in [('MD_main_103',take('AB')),('MD_control_2',take('C')),('MD_archive_98',take('D')),('MD_phase_7',take('H')),('MD_210',queue),('MD_all_521',allmd),('pure_9',pure),('source_210',coords),('steps_300',cal),('test_210',metrics),('markers_8',extras),('summary',stats)]:save(i,j)
for z in stats:
 if not z['run']:print({key:round(val,6)if isinstance(val,float)else val for key,val in z.items()})
print('Готово. Максимальная невязка по архиву',max(u['abs_err']for u in audit))
def manifest(v):
 return dict(id=v['id'],code=v['code'],group=v['priority'][0],system=v['system'],T_K=v['T_K'],el1=v['el1'],el2=v['el2'],el3=v['el3'],x1=v['x1'],x2=v['x2'],x3=v['x3'],N1_800=v['n1'],N2_800=v['n2'],N3_800=v['n3'],H_exp_kJ_mol=v['H_kJ_mol'],table=v['location'])
mains=[dict(id='REF-'+p['system']+'-1566',code='',group='REF',system=p['system'],T_K=1566,el1=p['system'],el2='',el3='',x1=1,x2=0,x3=0,N1_800=800,N2_800=0,N3_800=0,H_exp_kJ_mol='',table='Жидкий эталон опыта 4')for p in pure if not p['file_old']]+[manifest(k)for k in take('AB')]
assert len(mains)==len({(v['system'],v['T_K'],v['N1_800'],v['N2_800'])for v in mains})==106
assert all(v['N1_800']+v['N2_800']+v['N3_800']==800 for v in mains)
save('MD_106',mains)
save('MD_plus_2',[manifest(k)for k in take('C')])
