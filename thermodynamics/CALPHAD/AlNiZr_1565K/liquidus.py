"""Номинальные составы, проверка соседства ликвидуса при 1565 К с шагом 5 К и локальной бисекцией."""
from points import *
def estimate(db,rows,nd=1000):
 w=makews(db,nd)
 xx=[vec(r)for r in rows];cnt=len(xx);t0=time.time()
 scans=[]
 for T in [1323.15,1400,1500,1560,1565,1570,1650,1750,1850,2000,2150]:
  w.conditions[v.T]=T
  states=[]
  for x in xx:
   try:res=single(w,x)
   except ValueError:res=single(makews(db,1800,T),x)
   states.append(res['phases'])
  scans.append((T,states));print(T,collections.Counter(states).most_common(4),time.time()-t0,flush=True)
 assert set(scans[-1][1])=={'LIQUID'}
 res=[]
 for i,r in enumerate(rows):
  route={f'ph_{T:g}K':sts[i] for T,sts in scans}
  j=max([k for k,(T,sts)in enumerate(scans)if sts[i]!='LIQUID'],default=-1)
  if j<0:
   res.append(dict(code=r['code'],bound='below_range',lo_K='',hi_K=1323.15,Tmid_K='',below='',**route));continue
  lo=scans[j][0];hi=scans[j+1][0];last=scans[j][1][i]
  while hi-lo>.3:
   mid=.5*(lo+hi);w.conditions[v.T]=mid
   try:p=single(w,xx[i])['phases']
   except ValueError:p=single(makews(db,2000,mid),xx[i])['phases']
   if p=='LIQUID':hi=mid
   else:lo=mid;last=p
  res.append(dict(code=r['code'],bound='bracket',lo_K=lo,hi_K=hi,Tmid_K=(lo+hi)/2,below=last,**route))
 save('liquidus.csv',res)
 print('elapsed',time.time()-t0)
if __name__=='__main__':estimate(build(),readinputs())
