from assoc import solve
import numpy as np,pandas as pd,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
pts=[]
for T,xs in [(1568,[.2,.3,.4,.5,.6,.7]),(1485,[.4])]:
 for y in xs:
  x=[y,(1-y)*.46,(1-y)*.54]
  h2=solve(x,T,False)
  h3=solve(x,T,True)
  e=0.05;gh=h3[1]-T*(solve(x,T+e,True)[1]-solve(x,T-e,True)[1])/(2*e)
  pts.append([T,y,*x[1:],h2[0],h3[0],gh,gh-h3[0],h3[2],h3[3],h3[4]])
s=pd.DataFrame(pts,columns='T Al Cu Zr Z2 Z3 Z3_GH GH_minus_H residual starts spread'.split())
print(s.round(4).to_string(index=False));s.to_csv('results/Zhou1999_check.csv',index=False)
