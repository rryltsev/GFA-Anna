"""Повторная проверка материального баланса, отбора и контрольных таблиц."""
from collect import *
from collections import Counter
def validate():
 charge=np.array([[84.264,0.,0.],[0.,41.554,23.740],[0.,48.405,27.560],[75.533,0.,0.],[0.,22.726,40.206]])
 e=['Al','Ni','Zr']
 steps=read('input/AN_137.csv')
 assert len(steps)==137
 errors=[]
 for r in steps:
  n=charge[int(r['series'])-1]
  x0=n/n.sum()
  n[e.index(r['added'])]+=float(r['dn_mmol'])
  x1=n/n.sum()
  mid=(x0+x1)/2
  assert max(abs(np.array([f(r['end_'+k])for k in e])-x1))<1.e-9
  assert max(abs(np.array([f(r['bath_'+k])for k in e])-mid))<1.e-9
  if r['included']=='1':errors.append(abs(mid[0]-f(r['xAl'])))
 print('bath: 137 steps OK, max |midpoint - printed xAl| (91)',max(errors))
 main=dt('results/AlNiZr_91.csv');ctrl=dt('results/WS_marked_33.csv')
 a=dt('results/first_75.csv');b=dt('results/review_16.csv')
 assert len(main)==91 and len(ctrl)==33 and not main.keys()&ctrl.keys()
 assert len(a)==75 and len(b)==16 and a.keys()|b.keys()==main.keys()
 assert Counter(r['previous']for r in a.values())==Counter(A=65,D=10)
 assert all(r['flag_a']=='1' for r in ctrl.values()) and all(r['flag_a']=='0' for r in main.values())
 assert {k for k,r in main.items()if r['A_phase']!='L'}=={'AN-4.%02d'%i for i in range(8,15)}
 assert sum(r['A_phase']=='L' and r['source_liq_range']=='1'for r in main.values())==78
 assert {k for k,r in main.items() if f(r['bath_A_fL'])>.99999 and r['A_phase']!='L'}=={'AN-4.08'}
 for m in 'ABCDE':
  assert {k for k,r in ctrl.items() if f(r[m+'_fL'])<.99999}=={'AN-4.15','AN-4.16'}
 for name in ['cell_A_fL','A_fL_1560','A_fL_1570']:
  assert all((f(r[name])>.99999)==(r['A_phase']=='L')for r in main.values())
 for r in main.values():
  x=np.array([f(r['x'+k])for k in e])
  assert abs(x.sum()-1)<1.e-9 and sum(int(r['N_'+k]) for k in e)==800
  xL=np.array([f(r['liquid_x'+k])for k in e])
  assert max(abs(x-f(r['A_fL'])*xL-f(r['A_fS'])*np.array([.75,0.,.25])))<1.e-7
 assert set(dt('results/Hmix_forcedL.csv'))==set(main)
 assert all(abs(f(r['A_Hmix_forcedL_kJmol'])-f(r['independent_RK_A_kJmol']))<1.e-6 for r in read('results/Hmix_forcedL.csv'))
 assert sum(int(r['agreement'])for r in read('results/TPD.csv'))==124
 re=read('results/reimport.csv')
 assert len(re)==124 and all(r['phases_identical']=='1' and f(r['abs_dL'])<1.e-5 and f(r['abs_dG'])<.001 for r in re)
 test=read('results/check_binary.csv')
 assert len(test)==297 and all(abs(f(r['GM_binary'])-f(r['GM_merged']))<.001 and abs(f(r['L_binary'])-f(r['L_merged']))<1.e-5 for r in test)
 g=np.load(out/'grid240.npz')
 assert len(g['GM'])==29161 and np.all(np.isfinite(g['GM']))
 assert np.max(abs(np.nansum(g['amount'],axis=1)-1))<1.e-7
 print('91 + 33 and 75 + 16 OK. Mass balance, phases, TDB round trip, enthalpies, 297 binary checks and grid OK.')
if __name__=='__main__':validate()
