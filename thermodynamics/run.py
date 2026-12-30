"""Rebuild audit outputs from exported values. Does not start any MD jobs."""
from pathlib import Path
import subprocess,sys,json,os
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
for name in ['analyze.py','CALPHAD/binary.py','CALPHAD/AgCuGa_fit.py','FM/consistency.py','additional.py','register.py','pictures.py']:
    p=P/name
    print('Running',name,flush=True)
    subprocess.run([sys.executable,'-B',p.name],cwd=p.parent,check=True,env={**os.environ,'PYTHONUTF8':'1'})
d=json.loads((P/'input/detailed_results.json').read_text(encoding='utf8'))
assert len(d)==len(set((r['model'],r['benchmark_id']) for r in d))==288
bad=[]
for r in d:
    if r['status']=='success':continue
    cc={name:v for name,v in r['components'].items() if v.get('status')!='success'}
    tag='failed' if any(v.get('status')=='failed' for v in cc.values()) else 'missing'
    bad.append((r['model'],r['benchmark_id'],r['system'],r['composition'],tag,' | '.join(k+' = '+str(v.get('error')) for k,v in cc.items())))
z=pd.DataFrame(bad,columns='model key system comp reason archive_message'.split())
assert z.reason.value_counts().to_dict()=={'missing':57,'failed':2}
z.to_csv(P/'FM/incomplete.csv',index=False)
a=pd.read_csv(P/'output/references.csv')
assert len(a)==862 and a.flag.notna().sum()==222
b=a.dropna(subset=['em','eg'])
assert len(b)==737 and b.flag.notna().sum()==140
g=pd.read_csv(P/'output/Gibbs.csv');g=g[(g.Me=='Cu')&(g.xAl==.4)&(g.shareMe==.5)]
assert np.isclose(g.Gmix.item(),-70.54,atol=.005)
s=pd.read_csv(P/'output/binary_filters.csv').iloc[0]
np.testing.assert_allclose(s[['Miedema','CALPHAD','GRACE']].to_numpy(float),[5.90,1.70,3.35],atol=.005)
t=pd.read_csv(P/'FM/scores.csv');t=t[t.target=='poolH']
assert len(t)==5 and (t.ord==14).all() and (t.minima==5).all()
from FM.trajectory_check import check
# 1 bar times 10 cm^3/mol, artificial constant state for a conversion test.
x=pd.DataFrame(dict(step=np.arange(100),N=1000,T_K=1500,pe_eV=-5000,ke_eV=180,P_bar=1,V_A3=16605.39067))
test,blocks,tail=check(x,1,10)
assert abs(test.loc['p0V','mean']-.001)<1e-7 and len(blocks)==10 and tail==0
print('All audit checks passed.')
