"""External anchors only. These data are excluded from the 141-record comparison."""
from sector import *
spec['r_pm'].update({'Mg':160.1,'La':187.9})
for pair,heat in {'La-Ni':-27,'La-Co':-17,'La-Cu':-21,'La-Al':-38,'Y-Cu':-22,'Y-Mg':-6,'Mg-Cu':-3}.items():
    spec['h_kJ_mol'][pair]=heat
    hdict[frozenset(pair.split('-'))]=heat
rows=[]
decisions=[]
for s in ['Y-Cu-Mg','La-Co-Al','La-Ni-Al','La-Cu-Al']:
    if s=='Y-Cu-Mg':
        g=read('MgCuY')
        k=g.loc[g.D_mm.idxmax()]
        leader=np.array([k.Y,k.Cu,k.Mg],dtype=float)/100
    else:
        a=read('La_optima')
        k=a[a.element==s.split('-')[1]].iloc[0]
        leader=np.array([k.L,k.X,k.Al],dtype=float)/100
    q=scalar_set(s)
    rows.append(q)
    for mode in ['third','alpha']:
        h=q[q['mode']==mode].sort_values('P')
        coords=pp(h)
        for rule,pred in [('rank2',coords[[1]]),('rank12',coords[:2]),('six',coords)]:
            decisions.append(dict(system=s,mode=mode,method=rule,leader=fmt(leader),
                             d=dist(pred,leader).min(),proposals=' | '.join(map(fmt,pred))))
write('external_points',pd.concat(rows))
write('external',decisions)
print(pd.DataFrame(decisions).query("method=='rank12'").round(4).to_string(index=False))
