"""Re-run the first stage offline from the bundled numeric inputs."""
from pathlib import Path
import os, pandas as pd,numpy as np,re,itertools
from direct import data
from assoc import solve
os.chdir(Path(__file__).resolve().parent)
O=Path('results');O.mkdir(exist_ok=True)
def read(f):return pd.read_csv('input/'+f+'.csv')
def put(d,name):
 d.to_csv(O/(name+'.csv'),index=False,float_format='%.11g')
def scores(d,h,models,label,sys='system'):
 rows=[]
 for m in models:
  s=d[[h,m,sys]].dropna();e=s[m]-s[h];ma=e.abs().groupby(s[sys]).mean()
  rows.append(dict(group=label,method=m,n=len(e),systems=len(ma),mae=e.abs().mean(),bias=e.mean(),rmse=np.sqrt((e*e).mean()),mae_equal=ma.mean(),bias_equal=e.groupby(s[sys]).mean().mean(),neg=int((e<0).sum()),slope0=e@s[h]/(s[h]@s[h]) if len(s) and s[h]@s[h] else np.nan))
 return rows
a=read('dataset');p=read('pred');q=a.merge(p,on=['xB','pair'],validate='1:1');assert len(q)==len(a)==27640 and q.pair.nunique()==375
rk=read('rk').set_index('System')
assert len(rk)==2415 and rk.index.is_unique
co={k:v/1000 for k,v in zip(rk.index,rk.to_numpy())}
def polynomial(x,y,v):return x*y*np.polynomial.polynomial.polyval(x-y,v)
def R(x):
 v=0.
 for i,j in itertools.combinations(x,2):
  if i<j:c=co[i+'-'+j]
  else:c=co[j+'-'+i]*[1,-1,1,-1]
  v+=polynomial(x[i],x[j],c)
 return v
for name,s in p.groupby('pair'):
 y=s.xB.to_numpy();np.testing.assert_allclose(polynomial(1-y,y,co[name]),s.RKfile,atol=.000501,rtol=0)
ext=[];b1=[]
for name,s in q.groupby('pair'):
 b1+=scores(s,'H',['MD','RKfile'],name,'pair')
 if len(s)==99 and s.H.abs().max()>5:
  r=s.loc[s.H.abs().idxmax()];m=s.loc[s.MD.abs().idxmax()];ext.append([name,r.xB,r.H,m.xB,m.MD,100*abs(r.xB-m.xB),100*abs(r.xB-.5)])
ex=pd.DataFrame(ext,columns='pair xB_ref H_ref xB_M H_M dx_atpct dx_half_atpct'.split());assert len(ex)==120
put(ex,'D1_extrema');put(pd.DataFrame(b1),'D1_systems375')
overall=[]
for tag,s in [('all375',q),('abs_gt10',q[q.H.abs()>10]),('positive',q[q.H>0]),('negative',q[q.H<0]),('less_minus10',q[q.H< -10]),('gt10',q[q.H>10])]:
 overall+=scores(s,'H',['MD','RKfile'],tag,'pair')
mape=(q.loc[q.H.abs()>10].eval('(MD-H)/H')).abs().mean()
print('D1 MAPE, extremum, vs 0.5',mape,ex.dx_atpct.mean(),ex.dx_half_atpct.mean())
assert round(mape*100)==34 and round(ex.dx_atpct.mean(),1)==7.4
tr=read('ternary52');tr.columns='system a b c H exp dig C2_paper doi'.split()
assert len(tr)==52 and np.allclose(tr.a+tr.b+tr.c,100)
tr['d_inf']=(tr[['a','b','c']]/100-1/3).abs().max(axis=1)
tr['RK']=[R(dict(zip(r.system.split('-'),[r.a*.01,r.b*.01,r.c*.01]))) for r in tr.itertuples()]
for m in ['C2_paper','RK']:tr['e_'+m]=tr[m]-tr.H
for label,t in [('paper52',tr),('exp50',tr[tr.exp=='yes']),('exo',tr[tr.H<0]),('endo',tr[tr.H>0]),('exo_strong',tr[tr.H<-10]),('paper_5pct',tr[tr.d_inf<=.05]),('exo5pct',tr[(tr.H<0)&(tr.d_inf<=.05)])]:
 overall+=scores(t,'H',['C2_paper','RK'],label)
put(tr,'D2_paper52');put(pd.DataFrame(overall),'Deffrennes_replay')
assert round((tr.C2_paper-tr.H).abs().mean(),1)==1.6
def comp(form):
 x={i:float(j) for i,j in re.findall(r'([A-Z][a-z]?)([0-9.]+)',form)}
 if not x:return {}
 assert abs(1-sum(x.values()))<.002,form
 return {a:b/sum(x.values()) for a,b in x.items()}
def key(f):
 try:return str(sorted((k,round(v,8)) for k,v in comp(f).items()))
 except AssertionError:return "invalid"
m=read('md');m=m[~((m.T_file==2045)&m.key.str.startswith('Cu-Al-Zr/'))].copy();m['k']=m.form.map(key)
pur=m[m.k=='[]'].set_index(['block','T_file','form']).H_record.to_dict()
m=m[m.k!='[]']
d=read('appendix').query('idx>278')[['idx','sys','form','temp','exp','m','g','ref']].rename(columns={'sys':'system','exp':'H','m':'M','g':'G','ref':'old_ref'})
d['k']=d.form.map(key);d=d.merge(m.drop(columns='form'),on='k',how='left');d['dT']=d.T_file-d.temp
d['cnt']=d.groupby('idx').idx.transform('size')
d=d[(d.cnt==1)|(d.dT.abs()<=.2)].copy().drop(columns='k').sort_values('idx').reset_index(drop=True)
assert d.idx.is_unique and len(d)==584 and d.T_file.notna().all()
d['H_rebuilt']=[r.H_record-sum(v*pur[r.block,r.T_file,k] for k,v in comp(r.form).items()) for r in d.itertuples()]
d['diff_rebuilt']=d.H_rebuilt-d.G
d['d_inf']=d.form.map(lambda f:max(abs(t-1/len(comp(f))) for t in comp(f).values()))
d['RK']=d.form.map(lambda f:R(comp(f)))
assert max(abs(d.RK-d.form.map(lambda f:R(dict(reversed(list(comp(f).items())))))))<1e-9
d['known']=d.form.map(lambda f:sum('-'.join(p) in set(a.pair) for p in itertools.combinations(sorted(comp(f)),2)))
put(d[d.dT.abs()>.2],'MD_temperature_flags')
put(d.groupby(['system','temp','T_file']).agg(n=('idx','size'),mean_Trecord=('T_record','mean'),mean_abs_diff=('diff_rebuilt',lambda x:x.abs().mean()),max_abs_diff=('diff_rebuilt',lambda x:x.abs().max())).reset_index(),'MD_match')
B=read('points');C=read('ternary')
def cal(x,T,cs):
 ans=0
 for k,v in cs.items():
  i,j=k.split('-')
  if i not in x or j not in x:continue
  ls=[]
  for row in v:
   a,b,c,d,e=(list(row)+[0]*5)[:5]
   ls.append((a-c*T-d*T*T+2*e/T)/1000)
  ans+=polynomial(x[i],x[j],ls)
 return ans
base={'Al-Cu':[(-66622,8.1),(46800,-90.8,10),(-2812,0)],
 'Al-Zr':[(-125000,35),(-10000,5.57),(15750,0)],
 'Cu-Ni':[(12048.61,1.29893),(-1861.61,.94201)],
 'Cu-Zr':[(-61685.53,11.29235),(-8830.66,5.04565)],
 'Ni-Zr':[(-232280.21,74.1438,0,-.01384),(-88738.49,47.3991,0,-.003548),(23758,-14.9104)],
 'Al-Ni':[(-207109.28,41.31501),(-10185.79,5.8714),(81204.81,-31.95713),(4365.35,-2.51632),(-22101.64,13.16341)]}
coeff=read('coefficients')
binp={k:g[['a','b','c','d','e']].values for k,g in coeff.query("role=='main'").groupby('system')}
d['C']=d.idx.map(dict(zip(B.query("role=='main'").idx,B.query("role=='main'").H_CALPHAD))|dict(zip(C.idx,C.C2)))
for r in d[d.C.notna()].itertuples():assert abs(r.C-cal(comp(r.form),r.temp,binp if r.block=='binary' else base))<1e-7
out=[];b=d[d.block=='binary'].copy();t=d[d.block=='triple'].copy()
for r in b.itertuples():
 x=comp(r.form);i,j=sorted(x);k=i+'-'+j;s=p[p.pair==k];aa=a[a.pair==k].sort_values('xB');v=x[j]
 v0=dict(idx=r.idx,pair=k,xB=v,MD=np.interp(v,s.xB,s.MD),MD_on_grid=abs(v*100-round(v*100))<1.e-5,source_in_375=len(aa)>0)
 if len(aa):
  ab=aa[abs(aa.xB-v)<.0100001]
  if len(ab) and ab.xB.min()-1.e-8<=v<=ab.xB.max()+1.e-8:
   v0.update({'D_ref':np.interp(v,ab.xB,ab.H),'D_T':np.interp(v,ab.xB,ab['T'])})
 out.append(v0)
b=b.merge(pd.DataFrame(out),on='idx');b['M_minus_MD']=b.M-b.MD
put(b,'binary157');put(t,'ternary427')
print('checkpoint deltas',len(d[d.dT.abs()>.2]),d[d.dT.abs()>.2].groupby(['system','temp','T_file']).size().to_dict())
print('M delta',b.M_minus_MD.abs().describe(),b.D_ref.notna().sum())
print(b.nlargest(8,'M_minus_MD')[['idx','system','M','MD','H']].round(2))
print(b.nsmallest(8,'M_minus_MD')[['idx','system','M','MD','H']].round(2))
print('3-way joint',set(tr.system)&set('-'.join(sorted(v.split('-'))) for v in t.system))
scores_all=[];pairs=[];rng=np.random.default_rng(29122026)
def compare(group,s,mods):
 assert s[mods].notna().all().all()
 scores_all.extend(scores(s,'H',mods,group))
 if not len(s):return
 for v,w in itertools.combinations(mods,2):
  delta=(s[v]-s.H).abs()-(s[w]-s.H).abs()
  ds=delta.groupby(s.system).mean().to_numpy()
  ci=np.quantile(rng.choice(ds,size=(10000,len(ds))).mean(axis=1),[.025,.975]) if len(ds)>=6 else [None,None]
  loo=(ds.sum()-ds)/(len(ds)-1) if len(ds)>1 else [np.nan]
  pairs.append([group,v,w,len(s),len(ds),delta.mean(),ds.mean(),(ds<0).sum(),(ds>0).sum(),min(loo),max(loo),*ci])
b4=b[b.C.notna()];t4=t[t.C.notna()]
for label,s in [('bin157',b),('tern427',t),('bin118',b4),('tern266',t4)]:
 mods=['M','G','RK']+(['C'] if s.C.notna().all() else [])
 if 'MD' in s:mods+=['MD']
 compare(label,s,mods)
 for tol in [.2,5]:
  compare(label+'_dT'+str(tol),s[s.dT.abs()<=tol],mods)
 for sys,u in s.groupby('system'):compare(label+'_'+sys,u,mods)
for cut,u in [('bin_seen',b[b.known==1]),('bin_unseen',b[b.known==0]),('bin_supported',b[b.D_ref.notna()]),('on_grid',b[b.MD_on_grid]),('neg_strong',b[b.H< -10]),('weak',b[b.H.abs()<=10]),('endo_strong',b[b.H>10])]:compare(cut,u,['M','MD','RK','G'])
for deg,u in t.groupby('known'):compare('tern_known'+str(deg),u,['M','G','RK'])
for window in [.025,.05,.10]:
 s=t[t.d_inf<=window]
 compare('center'+str(window),s,['M','G','RK'])
 compare('nearest'+str(window),s.loc[s.groupby('system').d_inf.idxmin()],['M','G','RK'])
 y=t4[t4.d_inf<=window]
 if len(y):compare('Zr_center'+str(window),y,['M','G','RK','C'])
z=t.query("system=='Al-Cu-Zr'").copy();z['cut']=np.where(z.idx<540,'Zr','Al')
for cut,s in z.groupby('cut'):compare('cut_'+cut,s,['M','G','RK','C'])
F=read('fm_points');bs=read('pairs');F=F[~F.key.str.startswith('FORM')]
g=bs[bs.i>278].merge(F.pivot(index='key',columns='model',values='h'),left_on='id',right_index=True).merge(d[['idx','H','system','RK','C','G','M']],left_on='i',right_on='idx')
methods=['M','RK','G']+[m for m in F.model.unique() if m in g and g[m].notna().all()]
assert len(g)==16 and np.max(abs(g.GRACE-g.g1))<1e-7
put(g,'FM16');compare('FM16',g,methods)
for nm,f in g.groupby(g.id.str[:3]): compare('FM16_'+nm,f,methods)
compare('FM13',g[g.C.notna()],methods+['C'])
put(pd.DataFrame(scores_all),'comparison')
put(pd.DataFrame(pairs,columns='group first second n systems delta_points delta_equal first_better second_better loo_min loo_max ci025 ci975'.split()),'paired')
ap=data();ap['flag_dx']=ap.dx.abs()>.0015
ap['d_inf']=(ap[['Al','Cu','Zr']]-1/3).abs().max(axis=1)
ap['use']=(~ap.flag_dx)&(ap.x_print>0)
for i,r in ap.iterrows():
 x={k:r[k] for k in ['Al','Cu','Zr']};v=r.x_print
 y={'Al':.55*(1-v),'Cu':.45*(1-v),'Zr':v} if r.table==3 else {'Al':v,'Cu':.46*(1-v),'Zr':.54*(1-v)}
 for label,x0 in [('',x),('_nominal',y)]:
  ap.loc[i,'RK'+label]=R(x0);ap.loc[i,'C2'+label]=cal(x0,1485,base)
 ap.loc[i,'d_nominal']=max(abs(xi-1/3) for xi in y.values())
put(ap,'W1998')
primary=[]
for label,s in [('accepted',ap[ap.use]),('near',ap[ap.use&(ap.d_inf<=.05)]),('near_nominal_all',ap[(ap.d_nominal<=.05)]),('all_no_ends',ap[ap.x_print>0])]:
 for k,ss in [('both',s),*list(s.groupby('table'))]:primary+=scores(ss,'H',['C2','RK','C2_nominal','RK_nominal'],label+'_'+str(k),'table')
put(pd.DataFrame(primary),'W1998_scores')
print(pd.DataFrame(primary).query("group=='near_both'").round(3))
