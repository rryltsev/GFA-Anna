"""Reconcile immutable input tables and queue. No job submission."""
from pathlib import Path
import pandas as pd
import numpy as np
import hashlib,csv,json
p=Path(__file__).resolve().parent
t=p.parents[1];fm=t/'FM';s=p.parent/'stage1'
def get(name,base=s/'results'):return pd.read_csv(base/(name+'.csv'))
def save(a,name):a.to_csv(p/(name+'.csv'),index=False,float_format='%.12g')
def keyed(path):
 with path.open(encoding='utf-8-sig') as f:return {r['id']:r for r in csv.DictReader(f)}
q=keyed(fm/'MD_queue.csv');live=fm/'MD_live/r01';r=keyed(live/'candidates.csv')
assert set(q)==set(r) and len(q)==97 and all(all(r[i][k]==v for k,v in row.items()) for i,row in q.items())
assert all(x['approved']=='no' for x in r.values())
refs=get('MD_refs_v3',fm).fillna('');src=get('references',live).fillna('')
assert sorted(zip(refs.el,refs.T_K,refs.queue_alloys,refs.file))==sorted(zip(src.element,src.T_K,src.candidate_alloys,src.archive_file))
phase=get('MD_210_phase_v3',fm);md=get('md',s/'input')
pure={(a.form,a.T_file):a.key for a in md.itertuples() if a.form.isalpha()}
assert all(bool(a.file)==((a.el,a.T_K) in pure) for a in refs.itertuples())
for i,row in q.items():
 if not row['code']:continue
 a=phase[phase.code==row['code']].iloc[0]
 assert a.id==i and a.T_K==int(row['T_K'])
 assert set(a.requires_refs.split('|'))=={f"REF-{row['el'+k]}-{a.T_K}" for k in '123'}
 assert all(a['n'+k]==int(row['N'+k+'_800']) and a['el'+k]==row['el'+k] and abs(a['x'+k]-float(row['x'+k]))<1e-8 for k in '123')
old=get('old_GRACE_214',fm/'MD_210/tables')
assert len(old)==214
for i,row in q.items():
 if not row['code']:continue
 hit=old[(old.system==row['system'])&(old.T_file==int(row['T_K']))]
 assert not any((hit.n1==int(row['N1_800']))&(hit.n2==int(row['N2_800']))&(hit.n3==int(row['N3_800'])))
a=get('appendix',t/'appendix_A/data');f=get('MD_temperature_flags')
cn=get('W2000_link138');assert cn.match_count.eq(1).all()
f=f.merge(a[['id','kind','MD']],left_on='idx',right_on='id',validate='1:1')
assert len(f)==213
f['T_source']=f.temp
for row in cn.itertuples():f.loc[f.idx==row.idx,'T_source']=row.T
f['dT_source']=f.T_file-f.T_source
f['missing_refs']=['|'.join(e for e in z.system.split('-') if (e,z.T_source) not in pure) for z in f.itertuples()]
f['code']=f.idx.astype(str).map(phase.set_index('id').code)
f['in_queue']=f.idx.astype(str).isin(q)
f['action']=f.idx.astype(str).map(phase.set_index('id').action_v3)
f['T_source_status']=np.select([f.system.isin(['Al-Sc','Al-Nd']),f.system.eq('Al-Cu-Zr'),f.system.eq('Al-Gd')],['secondary','section_only','paper_evaluation'],default='run')
assert f.dT_source.ne(0).sum()==105
save(f[['idx','system','form','temp','T_file','T_record','T_source','T_source_status','dT_source','missing_refs','kind','MD','code','action','in_queue']],'temperatures')
coef=get('coefficients',s/'input');b=get('D1_binary')
binary=b[b.system.isin(['Al-Gd','Al-Nd','Al-Sc'])].copy()
def calc(z,T):
 x=z.xB
 return x*(1-x)*sum((u.a-u.c*T-u.d*T*T+2*u.e/T)*(1-2*x)**u.k for u in coef[(coef.system==z.system)&(coef.role=='main')].itertuples())/1000
for k in ['temp','T_file']:binary['C_'+k]=[calc(z,getattr(z,k)) for z in binary.itertuples()]
assert np.allclose(binary.C,binary.C_temp)
binary['delta']=binary.C_T_file-binary.C_temp
save(binary[['idx','system','xB','temp','T_file','C_temp','C_T_file','delta']],'binary_T')
print(binary.groupby('system').delta.agg(['min','max']))
d=get('dataset',s/'input').merge(get('pred',s/'input'),on=['pair','xB'],validate='1:1')
assert len(d)==27640 and d.pair.nunique()==375
d2=get('D2_paper52');assert len(d2)==52
v=get('D2_ternary');ac=get('W1998_full');ac=ac[ac.use].copy()
ac['label']=['AC-%d.%d.%02d'%(x.table,x.series,x.step) for x in ac.itertuples()]
tp=get('TPD',p);ac=ac.merge(tp[tp.group=='pending_phase'][['id','status']],left_on='label',right_on='id',validate='1:1')
assert len(ac)==87
res=[]
def score(group,a,methods):
 a=a.dropna(subset=methods+['H'])
 for method in methods:
  e=a[method]-a.H
  res.append([group,method,len(e),e.abs().mean(),e.mean(),(e**2).mean()**.5,(e<0).sum()])
score('D1_375',d,['MD','RKfile'])
score('D1_83',b[b.MD_on_grid],['MD','M'])
for name,y in [('all',d2),('exp',d2[d2.exp=='yes']),('nonexp',d2[d2.exp=='no'])]:score('D2_'+name,y,['C2_paper','RK'])
for w in [.025,.05,.1]:score('D2_window_'+str(w),d2[d2.d_inf<=w],['C2_paper','RK'])
score('D2_chapter',v,['RK','C2star','C3'])
for w in [.025,.05,.1]:
 subset=v[v.d_inf<=w];print('chapter',w,len(subset),subset.system.nunique())
 za=ac[ac.d_inf<=w];print('AC',w,len(za),za.status.value_counts().to_dict())
 if len(za):score('AC_window_'+str(w),za,['RK','C2star','C3'])
for k,y in [('all',ac),*ac.groupby('status')]:score('AC_'+k,y,['RK','C2star','C3'])
m=get('FM16');g=get('grace',fm)
m=m.merge(g[['key','U','poolH','poolU']],left_on='id',right_on='key',validate='1:1')
comp=get('components',fm);comp=comp[comp.model=='GRACE']
for k in ['H','U']:
 rebuilt=(comp.fraction*comp[k]).groupby(comp.key).sum()
 assert np.allclose(m.id.map(rebuilt),m['g1' if k=='H' else 'U'],atol=1e-7)
m['HminusU']=m.g1-m.U;m['HminusPool']=m.g1-m.poolH
m['archive_T']=m.idx.map(pd.concat([b,v]).set_index('idx').T_file)
m['phase_id']=m.idx.astype(str).map(phase.set_index('id').phase_id)
m['run_T']=m.idx.map(cn.set_index('idx')['T'])
save(m[['id','idx','system','T','archive_T','run_T','phase_id','g0','g1','dg','U','poolH','HminusU','HminusPool']],'FM16_check')
print(m[['dg','HminusU','HminusPool']].abs().agg(['mean','max']))
score('FM16_chapter',m,['g0','g1','U','poolH'])
df=pd.DataFrame(res,columns='group method n MAE bias RMSE negative'.split());save(df,'scores');print(df.to_string(index=False))
print('Queue matches r01. Historical inputs only. No submissions.')
gd=b[b.system=='Al-Gd'][['idx','xB','H']].copy()
x=1-gd.xB
gd['fit_eq2']=x*(1-x)*(-91.5-143*x-86*x**2+3600*x**3-12200*x**4+14500*x**5-5750*x**6)
gd['fit_minus_tab']=gd.fit_eq2-gd.H
gd['extrapolated']=gd.idx.between(286,288)
gd['two_sigma']=gd.idx.map(a.set_index('id').plusminus)
save(gd,'AlGd_fit')
print(gd.to_string(index=False))
cells=get('lineage',p)
assert len(cells)==52 and cells.solutions800.eq(1).all() and cells.cell_overlap.notna().sum()==6
assert (cells[['Al','Cu','Zr']].sum(axis=1)==800).all()
h=np.array([md[(md.form==e)&(md.T_file==1450)].H_record.item() for e in ['Al','Cu','Zr']])
ac0=f[f.system=='Al-Cu-Zr'].set_index('idx').loc[cells.idx]
diff=ac0.H_record.values-cells[['Al','Cu','Zr']].values@h/800-ac0.G.values
assert abs(diff).max()<=.005001
print('AC |reconstructed minus chapter| max',abs(diff).max())
assert set(ac.id)==set(tp[tp.group=='cell800'].id)
assert ac.status.eq('excluded_L_only').sum()==62
assert ac.set_index('id').status.sort_index().equals(tp[tp.group=='cell800'].set_index('id').status.sort_index())
print('OK')
