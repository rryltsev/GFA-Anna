from database import *
from collections import Counter
def fields():
 acc=[]
 mask=read('input/fig6_mask.csv')
 for m in ['A','P']:
  g=np.load(out/f'grid_{m}_1293.15.npz');fd={}
  for c,n,ph,fr in zip(g['CU'],g['NI'],g['phase'],g['amount']):
   phase=sorted([k for k,f in zip(ph,fr) if f>1.e-7])
   fd[round(100*c),round(100*n)]=int(phase==['LIQUID'])
  for r in mask:r[m]=fd[int(r['Cu_atpct']),int(r['Ni_atpct'])]
  for clear in [0,1]:
   sub=[r for r in mask if int(r['clear'])>=clear]
   cn=Counter((int(r['liquid_region']),r[m])for r in sub)
   prec=cn[1,1]/(cn[0,1]+cn[1,1]);rec=cn[1,1]/(cn[1,0]+cn[1,1]);iou=cn[1,1]/(cn[0,1]+cn[1,0]+cn[1,1])
   print(m,clear,len(sub),cn,'IoU',round(iou,4))
   acc.append(dict(model=m,clear_only=clear,N=len(sub),TP=cn[1,1],FP=cn[0,1],FN=cn[1,0],TN=cn[0,0],precision=prec,recall=rec,IoU=iou))
 save('figure6_checks.csv',mask);save('figure6_summary.csv',acc)
if __name__=='__main__':fields()
