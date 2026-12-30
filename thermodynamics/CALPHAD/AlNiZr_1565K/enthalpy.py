"""Дополнительный тест. Обязательное условие LIQUID, эталон чистые жидкости при той же T."""
from points import *
import symengine as se
T=1565.
def at(db,x):
 m=Model(db,elements,'LIQUID')
 ys=sorted(m.site_fractions,key=str)
 assert [str(k.species) for k in ys]==['AL','NI','ZR']
 fn=se.Lambdify([v.T,*ys],[m.GM,m.HM],backend='lambda')
 allx=np.vstack([x,np.eye(3)])
 def mix(T):
  y=fn(np.c_[np.full(len(allx),T),allx])
  return y[:-3]-x@y[-3:]
 h=mix(T)[:,1]
 step=.01
 htest=mix(T)[:,0]-T*(mix(T+step)[:,0]-mix(T-step)[:,0])/(2*step)
 assert np.max(abs(htest-h))<.002
 return h/1000
def main():
 rows=[r for r in readinputs() if r['included']=='1']
 x=np.array([vec(r)for r in rows])
 h={m:at(build(m),x)for m in models}
 hx=np.array([float(r['DH_expt']) for r in rows])
 # Independent check with the RK binary polynomials in the original TDBs, no ternary terms.
 a,b,c=x.T
 def poly(d,cv):return sum(co*d**k for k,co in enumerate(cv))
 rk=(a*b*poly(a-b,[-207109.28,-10185.79,81204.81,4365.35,-22101.64])+a*c*poly(a-c,[-184477.95,-20276.51,48183.91])+b*c*poly(b-c,[-232280.21+.01384*T*T,-88738.49+.003548*T*T,23758]))/1000
 print('max |hA-RK| kJ/mol',np.max(np.abs(h['A']-rk)))
 assert np.max(np.abs(h['A']-rk))<1.e-6
 assign={r['code']:r for r in csv.DictReader(open(root/'results/AlNiZr_91.csv',encoding='utf-8-sig'))}
 info=[assign[r['code']] for r in rows]
 data=[dict(code=r['code'],status=r['status'],xAl=r['xAl'],xNi=r['xNi'],xZr=r['xZr'],T_K='1565',A_equilibrium=r['A_phase'],Hexp_kJmol=hx[i],**{m+'_Hmix_forcedL_kJmol':round(v[i],7)for m,v in h.items()},A_minus_exp_kJmol=round(h['A'][i]-hx[i],7),independent_RK_A_kJmol=round(rk[i],7))for i,r in enumerate(info)]
 save('Hmix_forcedL.csv',data)
 summary=[]
 for group,select in [('all',lambda r:True),('authors_ranges',lambda r:r['source_liq_range']=='1'),('P',lambda r:r['status']=='P'),('review',lambda r:r['status']!='P'),('P_q64',lambda r:r['status']=='P' and r['q']=='0.64'),('P_q36',lambda r:r['status']=='P' and r['q']=='0.36')]:
  mask=np.array([select(r) for r in info])
  for m,est in h.items():
   e=(est-hx)[mask]
   summary.append(dict(group=group,model=m,N=len(e),MAE_kJmol=np.mean(abs(e)),RMSE_kJmol=np.mean(e**2)**.5,bias_kJmol=np.mean(e),max_abs_kJmol=np.max(abs(e))))
   if m=='A':print(group,len(e),'MAE, RMSE, bias',*(round(float(v),3)for v in list(summary[-1].values())[3:6]))
 save('Hmix_statistics.csv',summary)
if __name__=='__main__':main()
