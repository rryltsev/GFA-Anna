"""Balance checks and independent calculation of liquid derivatives, excluding the unary linear term."""
import numpy as np
from collections import Counter
from database import *
def mixing(x,T):
 a,n=x;z=1-a-n
 return (8.3145*T*(a*np.log(a)+n*np.log(n)+z*np.log(z))
  +a*n*(12048.61+1.29893*T+(-1861.61+.94201*T)*(a-n))
  +a*z*(-67897.6+18.0843*T+(-5634.86+3.3207*T)*(a-z))
  +n*z*(-232280.21+74.1438*T-.01384*T**2+(-88738.49+47.3991*T-.003548*T**2)*(n-z)+(23758-14.9104*T)*(n-z)**2)
  +a*n*z*(-88930*a+73360*n-85000*z))
def finite(x,T):
 h=2.e-5
 def dd(u):
  return (mixing(x+u*h,T)+mixing(x-u*h,T)-2*mixing(x,T))/h**2
 a=dd(np.array([1.,0.]));b=dd(np.array([0.,1.]));cross=.5*(dd(np.ones(2))-a-b)
 return np.linalg.eigvalsh([[a,cross],[cross,b]])[0]
def validate():
 sid=read('input/steps_129.csv');d=read('results/CuNiZr_119.csv')
 sn={x['code']:x for x in d}
 assert len(sid)==129 and len(d)==len(sn)==119 and set(sn)=={r['code']for r in sid if r['included']=='1'}
 assert Counter(r['group']for r in d)==dict(L=41,M=37,E=4,D=17,U=20)
 assert Counter(r['class_run']for r in d)=={'L':42,'L+S':47,'S':30}
 assert Counter(r['class_1565']for r in d)=={'L':41,'L+S':48,'S':30}
 assert all(r['P_phases']=='L' for r in d)
 n=np.array([[76.033,0,0],[0,43.049,24.595],[39.45,20.47,11.71],[74.755,0,0]])
 names=['Cu','Ni','Zr'];err=[]
 for r in sid:
  x=n[int(r['series'])-1];q=x/x.sum();x[names.index(r['added'])]+=float(r['dn_mmol']);mid=(q+x/x.sum())/2
  assert max(abs(np.array([float(r['bath_'+i])for i in names])-mid))<1.e-9
  if r['included']=='1':err.append(abs(mid[0]-float(r['xCu'])))
 print('119 of 129: max |printed-mid| in at.% Cu',max(err)*100)
 results=[]
 for r in read('results/thermo.csv'):
  s=sn[r['code']];T=int(r['T_K']);c=np.array([float(s['x'+k])for k in names])
  assert abs(c.sum()-1)<1.e-9 and sum(int(s['N_'+k])for k in names)==800
  assert float(s['Hexp'])==float(r['Hexp']) and r['agreement']=='1'
  assert abs(float(r['H_A'])-float(r['H_RK_A']))<1.e-7
  assert float(r['G_liq'])-float(r['G_eq'])>=-1.e-4
  e=finite(c[:2],T);ref=float(r['Hess_min'])
  assert np.sign(e)==np.sign(ref)
  total=np.zeros(3);diff=mixing(c[:2],T)
  for j in [1,2]:
   f=float(r['meta_amount'+str(j)]or 0)
   if f:
    z=np.array([float(r['meta_p'+str(j)+'_x'+l])for l in names])
    total+=f*z;diff-=f*mixing(z[:2],T)
  assert max(abs(total-c))<1.e-7
  results.append(dict(code=r['code'],T=T,eig_model=ref,finite_diff=e,abs_deig=abs(ref-e),gap_model=float(r['gap_G_L']),gap_check=diff,abs_dG=abs(diff-float(r['gap_G_L']))))
 print('Hessian max diff, min absolute, liquid split dG max residual',max(g['abs_deig']for g in results),min(abs(g['eig_model'])for g in results),max(g['abs_dG']for g in results))
 assert max(g['abs_dG']for g in results)<.005
 save('Hessian_checks.csv',results)
 for v0 in [1565,1566,1568]:
  path=out/f'grid_A_{v0}.npz'
  g=np.load(path)
  a=g['CU'];b=g['NI'];p=g['phase'];y=np.nan_to_num(g['xphase']);f=np.nan_to_num(g['amount'])
  assert np.all(np.isfinite(g['GM']))
  dx=np.max(abs((f[:,:,None]*y).sum(1)-np.c_[a,b,1-a-b]));df=np.max(abs(f.sum(1)-1.))
  print(v0,len(a),dx,df);assert dx<1.e-7 and df<1.e-7
 print('Checks passed')
if __name__=='__main__':validate()
