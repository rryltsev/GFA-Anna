"""Prespecified sensitivity to the new structural points. Frozen phase registry is not altered."""
from round8.strict import *
from gfa_bench.phys_phases import _hull_calc,redistribute,phase_from_rows
from branch_H.method.hphase import import_phases
inp={'partial':P('round4/phases/partial.csv'),'structural':P('round6/phases/structural.csv')}
a=R/'phase_search/amendments.csv'
def phase_lock():
 dest=R/'structure_protocol.json'
 if '--freeze' in sys.argv:
  assert not dest.exists()
  write(dest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
      design='Retain all prior H centres and f=0.15. Experimental points as separate sensitivity only. Test jointly, singly, and without secondary CeCu7.1Ga3.9. Only in partial replace possible duplicates rather than double counting. No inference on new sections or stoichiometric phase stability.',
      sha256={str(f):sha(f) for f in [a,*inp.values(),P('gfa_bench/phys_phases.py'),R/'predictions.csv',R/'phase_test.py',R/'protocol.json']}))
  (R/'structure_protocol.sha256').write_text(sha(dest))
 assert sha(dest)==(R/'structure_protocol.sha256').read_text()
 for f,h in js(dest)['sha256'].items():assert sha(f)==h,f
def run():
 phase_lock()
 x=pd.read_csv(a).fillna('')
 d=pd.read_csv(R/'observations.csv',float_precision='round_trip');t=pd.read_csv(R/'predictions.csv',float_precision='round_trip').set_index('obs_id')
 res=[];centres=[];scores=[];det=[];regs=[]
 for (branch,s),changes in x.groupby(['mode','system']):
  inv=import_phases(inp[branch]);m=js(prev/branch/'models.json')['core'][s]
  g=d[d.system==s];X=g[['x1','x2','x3']].to_numpy();i,j=pairs(g);y=g.low.to_numpy()
  q=t.loc[g.obs_id]
  assert m['elements']==s.split('-')
  old=q[branch+'_core'].to_numpy();baseline=q.H.to_numpy()
  scenarios={'old':changes.iloc[:0],'combined':changes}
  if len(changes)>1:
   scenarios.update({v.formula:changes.loc[[k]] for k,v in changes.iterrows()})
  if s=='Ce-Cu-Ga':scenarios['no_secondary']=changes[changes.formula!='CeCu7.1Ga3.9']
  for name,am in scenarios.items():
   drop=set(am.replace_formula)-{''}
   assert drop<=set(m['phase_names'])
   rows=[q0 for q0 in inv if not (q0['system']==s and q0['formula'] in drop)]+am.to_dict('records')
   labels,mat=phase_from_rows(m['elements'],rows,mode='core')
   assert len(labels)==len(m['phase_names'])+len(am)-len(drop)
   mod=dict(m,phases=mat.tolist(),phase_names=labels)
   _hull_calc(mod)
   if name=='combined':
    for f,vec in zip(labels,mat):regs.append([branch,s,f,*vec])
   z=[];shift=[]
   for h,p in enumerate(m['centres']['H']):
    o=redistribute(p,mod['radii'],mod['planes'],f=.15)
    assert o['status'] in ['ok','boundary'] and o['residual']<1e-7
    xx=np.array(o['at_frac']);pp=np.array(o['products']);err=np.max(np.abs(.85*xx+.15*pp-p))
    assert err<1e-8 and min(pp)>-1e-7
    drift=50*abs(xx-np.array(m['details']['H15'][h]['at_frac'])).sum()
    shift.append(drift)
    centres.append([branch,s,name,h+1,o['status'],*p,*xx,*pp,drift,err])
    if o['status']=='ok':z.append(xx)
   pred=-50*abs(X[:,None,:]-np.array(z)).sum(axis=2).min(axis=1)
   if name=='old':np.testing.assert_allclose(pred,old,atol=1e-8,rtol=0)
   def pc(zz):
    u=zz[j]-zz[i];return np.where(u>1e-9,1.,np.where(u< -1e-9,0.,.5))
   new=pc(pred);dc=new-pc(old)
   res.append([branch,s,name,len(g),len(i),len(m['phase_names'])-3,len(labels)-3,pc(baseline).mean(),pc(old).mean(),new.mean(),dc.mean()*100,sum(dc>0),sum(dc<0),max(shift),top(old,2,y==y.max()),top(pred,2,y==y.max())])
   for obs,h0,h1 in zip(g.obs_id,old,pred):scores.append([branch,s,name,obs,h0,h1])
   for r0,r1,k0,k1 in zip(i,j,pc(old),new):
    if k0!=k1:det.append([branch,s,name,g.formula.iloc[r0],g.formula.iloc[r1],k0,k1])
 for fname,rows,hdr in [
  ('phase_centres',centres,'branch system scenario centre status h1 h2 h3 x1 x2 x3 p1 p2 p3 change_at_pct error'),
  ('phase_points',regs,'branch system formula x1 x2 x3'),
  ('phase_scores',scores,'branch system scenario obs_id old updated'),('phase_changes',det,'branch system scenario smaller larger old updated')]:
  save(pd.DataFrame(rows,columns=hdr.split()),R/(fname+'.csv'))
 f=pd.DataFrame(res,columns='branch system scenario n pairs phases_before phases_after H H15_old H15_new change_pp improved worse shift_at_pct Hit2_old Hit2_new'.split())
 print(f.round(5).to_string(index=False))
 save(f,R/'phase_effects.csv')
 u=f[f.scenario=='combined'].drop(columns='scenario').copy()
 u.branch=u.branch.map({'partial':'Частичное сечение + структуры','structural':'Структуры'})
 u.columns=['Основа','Система','Составов','Пар','Координат до','Координат после','C H','C H15 до','C H15 после','Изменение, п. п.','Пар улучшено','Пар ухудшено','Сдвиг центра, ат.%','Hit2 до','Hit2 после']
 rus(u,'H15_изменения')
if __name__=='__main__':run()
