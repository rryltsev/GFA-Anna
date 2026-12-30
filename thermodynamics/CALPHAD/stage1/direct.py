"""Manual double check against Witusiewicz et al. Z. Metallkd. 89, 704–713 (1998), pp.707–708.
Columns added element / mmol, printed x*1000, -H (kJ/mol atoms)."""
import pandas as pd
def data():
 out=[]
 for table,start,n0,s in [
 (3,1,[51.55,42.19,0],"""
Cu1.6538 0 15.8
Al2.0644 0 16.0
Zr0.9713 10 16.6
Zr1.5665 25 18.4
Cu1.5468 25 18.6
Al1.8939 25 18.0
Zr2.2111 45 21.3
Zr2.0029 63 25.4
Cu1.6806 62 24.4
Al2.0199 61 25.0
Zr2.1245 78 28.1
Zr2.8492 101 32.1
Cu1.6286 99 32.6
Al2.0310 98 31.5
Zr3.0147 119 35.5
Zr2.9445 140 36.5
Cu1.7278 139 36.7
Al2.1682 136 37.0
Zr2.8590 155 39.0
Cu1.5736 153 38.2
Al1.8754 151 38.0
Zr2.9928 169 40.9
Cu1.5814 167 40.7
Al1.9198 165 40.1
Zr3.2482 184 44.6
Cu1.8269 181 43.9
Al2.2645 179 43.1"""),
 (3,2,[44.05,35.95,20.07],"""
Cu1.717 197 46.4
Al2.098 193 46.4
Zr1.950 208 47.7
Zr2.126 224 48.4
Cu1.570 220 47.7
Al1.938 217 47.7
Zr2.486 234 48.4
Zr2.387 249 48.2
Cu1.681 246 48.7
Al2.024 242 48.5
Zr2.287 256 48.5
Zr2.812 273 48.9
Cu1.580 269 48.8
Al1.875 265 48.8
Zr2.814 281 48.9
Zr3.107 298 49.2
Cu1.665 294 49.2
Al2.064 290 49.1
Zr3.446 307 49.3
Zr3.426 323 49.5
Cu1.681 320 49.4
Al2.101 315 49.4
Zr3.028 329 49.5
Zr3.524 342 49.7
Cu1.655 344 49.7
Al1.976 344 49.7
Zr3.774 352 49.7
Zr3.903 367 49.7
Zr4.129 385 49.8
Cu1.964 384 49.7
Al2.598 383 49.7"""),
 (5,1,[0,32.10,37.90],"""
Cu1.676 0 15.4
Zr1.910 0 15.4
Al1.627 22 17.8
Al2.283 51 20.1
Al2.546 81 22.1
Cu1.646 79 22.0
Zr1.893 77 21.8
Al3.228 112 24.5
Al2.846 139 27.9
Al2.806 166 30.1
Cu1.530 163 30.2
Zr1.825 160 29.8
Al2.709 183 32.9"""),
 (5,2,[12.14,29.74,34.84],"""
Cu1.423 156 29.2
Zr1.609 153 28.9
Al2.035 174 30.3
Al2.554 199 32.4
Cu1.385 196 32.5
Zr1.592 193 32.1
Al2.328 214 34.3
Al2.998 239 38.1
Cu1.248 236 37.2
Zr1.439 232 36.1
Al3.310 258 38.9
Al3.469 283 39.6
Cu1.427 279 38.7
Zr1.637 275 39.2
Al4.070 302 39.1
Al3.829 325 40.0
Cu1.569 321 41.6
Zr1.847 316 41.1
Al4.781 343 43.4
Al4.151 365 45.6
Cu1.563 360 44.2
Zr1.856 355 43.5
Al4.303 376 48.3
Al4.051 394 48.3
Cu1.552 390 49.1
Zr1.830 385 48.2""")]:
  names=['Al','Cu','Zr']
  n=dict(zip(names,n0))
  for i,line in enumerate(s.strip().splitlines(),1):
   el,v,h=line.split(); delta=float(el[2:]);n[el[:2]]+=delta
   x={k:a/sum(n.values()) for k,a in n.items()}
   v=float(v)*.001
   check=x['Zr' if table==3 else 'Al']-v
   out.append(dict(table=table,series=start,step=i,element=el[:2],amount_mmol=delta,T=1485,x_print=v,**x,dx=check,H=-float(h)))
 return pd.DataFrame(out)
if __name__=='__main__':
 x=data()
 print(x.groupby(['table','series']).dx.agg(['size','min','max']))
 print(x[x.dx.abs()>.0015].round(5).to_string(index=False)[:1300])
