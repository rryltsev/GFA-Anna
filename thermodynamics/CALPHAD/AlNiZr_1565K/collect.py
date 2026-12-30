"""Сводка всех 91 строк и 33 дополнительных шагов. Рекомендации отделены от фазовых результатов."""
from pathlib import Path
import numpy as np,csv
from collections import Counter
root=Path(__file__).resolve().parent
out=root/'results'
def read(file):return list(csv.DictReader(open(root/file,encoding='utf-8-sig')))
def save(fname,rows):
 with (out/fname).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def dt(name):return {x['code']:x for x in read(name)}
def field(p):return {'tau1':'τ₁','tau2':'τ₂','tau3':'τ₃','tau6':'τ₆','tau7':'τ₇','Al3Zr':'Al₃Zr','NiZr2':'NiZr₂','Ni10Zr7':'Ni₁₀Zr₇','?':'Граница'}.get(p,p)
def check(q,a):
 return (a<=.08 or .28<=a<=.54 or a>=.66) if q==.64 else (a<=.29 or a>=.81)
def f(v):return float(v)
def df(v):return round(float(v),8)
def phase(r):return {'LIQUID':'L','LIQUID+AL3ZR_D023':'L + Al₃Zr'}[r['phases']]
def assemble():
 eq={(r['model'],r['T'],r['mode'],r['code']):r for m in 'ABCDE' for r in read('results/eq_'+m+'.csv')}
 pan=dt('input/pan_fields.csv');tpd=dt('results/TPD.csv');tl=dt('results/liquidus.csv')
 points=read('input/AN_137.csv')
 data=[];ctrl=[];groups=Counter()
 for r in points:
  if r['included']!='1' and r['marked_a']!='1':continue
  c=r['code'];a=f(r['xAl']);q=f(r['q'])
  def at(m='A',mo='nom',T=1565):return eq[(m,str(T),mo,c)]
  main=at()
  def frac(*args):return df(at(*args)['liquid'])
  mark=check(q,a)
  agree=all(at(m)['phases']=='LIQUID'for m in 'ABCDE')
  if r['included']=='1':
   assert mark==(r['old']!='H')
   if r['old']=='H':
    why='Вне интервалов § 3.1. Для этого состава база A даёт L + Al₃Zr.' if main['phases']!='LIQUID' else 'Вне интервалов § 3.1. Бинарная экстраполяция даёт L, но пропускает соседние двухфазные состояния.'
    tag='H'
   elif main['phases']!='LIQUID':
    why='В интервале жидкости по § 3.1. Во всех пяти вариантах для номинального разреза получается L + Al₃Zr.'
    if phase(at('A','bath'))=='L':why+=' Для средней ванны модель A даёт L.'
    tag='S'
   elif not agree:tag='B';why='Результат чувствителен к параметрам Al–Zr. Вариант B даёт L + Al₃Zr.'
   elif a>=.103 and a<=.2834 and q==.64:
    tag='R';why='В опыте 3 двухфазный шаг AN-3.21 при xAl = 0,2834 расположен рядом с этой точкой опыта 2. Проверить по сериям.'
   else:
    tag='P';why='В интервалах § 3.1. Все пять вариантов дают L. Это условный допуск для сопоставления.'
   groups[tag]+=1
  else:tag='a';why='В таблице статьи дана помета a. Исключено из 91, использовано для проверки.'
  tr=tl[c];b=tpd[c];pn=pan[c]
  result=dict(code=c,series=int(r['series']),step=int(r['step']),q=q,T_K=1565,xAl=a,xNi=f(r['xNi']),xZr=f(r['xZr']),Hexp_kJmol=f(r['DH_expt']) if r['DH_expt'] else '',source_liq_range=int(mark),flag_a=int(r['marked_a']),
   A_phase=phase(main),A_fL=frac(),A_fS=df(main['f_solid']),liquid_xAl=df(main['p1_xAl']),liquid_xNi=df(main['p1_xNi']),liquid_xZr=df(main['p1_xZr']),status=tag,reason=why,previous=r['old'],matching_row=r['md_match'],
   B_fL=frac('B'),C_fL=frac('C'),D_fL=frac('D'),E_fL=frac('E'),n_models_L=sum(phase(at(m))=='L' for m in 'ABCDE'),bath_xAl=f(r['bath_Al']),bath_xNi=f(r['bath_Ni']),bath_xZr=f(r['bath_Zr']),bath_A_fL=frac('A','bath'),cell_A_fL=frac('A','cell')if r['N_Al']else'',A_fL_1560=frac('A','nom',1560),A_fL_1570=frac('A','nom',1570),A_fL_end_diagnostic=frac('A','end'),
   N_Al=int(r['N_Al']) if r['N_Al'] else '',N_Ni=int(r['N_Ni']) if r['N_Ni'] else '',N_Zr=int(r['N_Zr']) if r['N_Zr'] else '',
   PanBMG_primary=field(pn['primary_field']),Gliq_minus_Geq_Jmol=round(max(f(b['Gliq_minus_eq']),0.),5),min_TPD_solid_Jmol=round(f(b['min_TPD_solid']),3),Tliq_model_K=round(f(tr['Tmid_K']),1) if tr['Tmid_K']else '',Tliq_scan=tr['bound'],article='Table 1' if q==.64 else 'Table 2')
  if tag=='a':ctrl.append(result)
  else:data.append(result)
 assert groups==Counter(P=75,H=7,S=6,B=2,R=1),groups
 assert len(ctrl)==33 and len(data)==91
 assert sum(r['A_phase']=='L'for r in ctrl)==31
 assert sum(r['A_phase']=='L'for r in data)==84
 save('AlNiZr_91.csv',data);save('WS_marked_33.csv',ctrl)
 save('review_16.csv',[r for r in data if r['status']!='P'])
 save('first_75.csv',[r for r in data if r['status']=='P'])
 print('main',groups,Counter((r['status'],r['previous'])for r in data))
 print('a flagged',Counter((r['series'],r['A_phase'])for r in ctrl))
 print('A vs 5',Counter((r['A_phase'],r['n_models_L'])for r in data))
 print('P bath',Counter(r['bath_A_fL']for r in data if r['status']=='P'))
 return data,ctrl
if __name__=='__main__':assemble()
