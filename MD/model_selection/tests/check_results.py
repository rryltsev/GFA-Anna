"""Offline integrity and metric checks. Run from the model-selection root."""
import json
import hashlib
import numpy as np
import pandas as pd
from pathlib import Path
f=Path('results')
j=json.loads((f/'acceptance.json').read_text())
assert j['passed'] and np.all(np.array(j['maxima'])<j['limits'])
q=pd.read_csv(f/'scores.csv')
full='nomad/cu46zr46al8_all'
short='nomad/cu46zr46al8'
a=dict(np.load('reference/'+full+'.npz'))
b=dict(np.load('reference/'+short+'.npz'))
idx=np.array([list(a['id']).index(k) for k in b['id']])
assert (a['forces'][idx]==b['forces']).all()
assert np.bincount(a['parent']).tolist()==[57,55,54,55]
assert np.allclose(-np.mean(a['stress'][:,:3],axis=1)*160.2176634,a['pressure'])
t=pd.read_csv(f/'technical.csv')
assert len(t)==10 and t.signs_ok.all() and max(t.max_trace_err_GPa)<.001
for name in ['dpa','mat-pro-omat']:
    c=dict(np.load(f/(name+'-cu46zr46al8_all.npz')))
    r=dict(np.load(f/(name+'-cu46zr46al8.npz')))
    assert np.max(abs(c['forces'][idx]-r['forces']))<1.e-5
    assert np.array_equal(c['id'],a['id'])
    y=q[(q.model==name)&(q.reference==full)&(q.Z==0)&(q.subset=='all')].iloc[0]
    assert abs(np.mean(abs(c['forces']-a['forces']))-y.mae)<1.e-8
    assert abs(abs(c['stress'][:,:3].mean(1)*160.2176634+a['pressure']).mean()-y.p_mae_GPa)<1.e-8
    uniq=q[(q.model==name)&(q.reference=='binary')&(q.Z==0)&(q.subset=='unique_all')].iloc[0]
    assert uniq.nframes==81
for x in ['Ni','Cu']:
    t=json.loads((f/f'mat-pro-omat-{x}-fast.json').read_text())
    assert t['bytes']==t['steps']*12000 and t['restart_pos_A']<1.e-5
p=pd.read_csv(f/'frame_errors.csv')
both=p[p.reference==full].pivot(index='id',columns='model',values='mae')
print('paired AIMD frames',len(both),'lower MAE on Mat-Pro-OMat',sum(both.dpa>both['mat-pro-omat']))
assert len(both)==221
md=pd.read_csv(f/'pilot_runs.csv')
for _,r in md.iterrows():
    tr=dict(np.load('runs/'+r.run_id+'.npz'))
    assert tr['xyz'].shape==(500,100,3) and np.allclose(np.diff(tr['thermo'][:,0]),20)
    assert np.isfinite(tr['xyz']).all()
    assert abs(tr['masses'].sum()*1.6605390666/np.mean(tr['L'][200:]**3)-r.density)<1.e-6
    assert abs(r.T_K*.99-r.T_ASE_K)<.0001
    assert r.status=='screening_only'
m=pd.read_csv('results/mode_pair8.csv')
assert m['mode'].value_counts().to_dict()==dict(offset=3458,twist5=1164)
assert m.groupby(['frame','center','mode']).size().max()==1
print('verified',len(md),'short MD runs,',len(q),'scores and',len(m),'projected observations')
