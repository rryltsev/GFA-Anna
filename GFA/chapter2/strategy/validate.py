from equations import *
from itertools import combinations
a=get('A0_roots')
rows=get('sector_roots')
for mode,d in [('alpha',4.72995138),('third',4.21832116),('A0',7.27458886)]:
    old=get(mode+'_matching')
    assert len(old)==72
    summ=get(mode+'_summary')
    base=summ.query("excluded=='none' and method=='rank12'").iloc[0]
    assert np.isclose(base.distance,d)
    f=get(mode+'_detail').query("method=='rank12'")
    assert len(f)==14 and f.n.sum()==141 and f.pairs.sum()==1033
    if mode=='A0':continue
    assert len(get(mode+'_stress'))==729
    assert np.allclose(get(mode+'_detail').query("method=='six'").distance.values,f.distance.values)
    assert (get(mode+'_error').residual<1e-7).all()
for s in systems:
    m=System(s)
    for k in range(3):
        t=Eq(m,'A0',k);r=t.M.diagonal();i,j=t.ij
        p=(np.sqrt(t.a*t.d)-t.b)/(np.sqrt(t.a*t.d)+t.b)
        for root in a[(a.system==s)&(a.ref==m.el[k])].to_dict('records'):
            x=parse(root['at']);u,v=(x-t.o)[t.ij]
            beta=p/(1+r[k]*(np.sqrt(t.a)*u-np.sqrt(t.d)*v)**2/(u*v*(np.sqrt(t.a*t.d)+t.b)**2))
            assert 0<beta<=p+1e-8 and abs(root['beta']-beta)<1e-7
    for mode in ['alpha','third']:
        for row in rows[(rows.system==s)&(rows['mode']==mode)].to_dict('records'):
            x=parse(row['at']);assert abs(m.P(x)-row['P'])<1e-7
assert len(get('certificate'))==79
assert len(get('axis_certificate'))==324
assert len(a)==54 and len(rows)==108
assert len(read('candidates'))==72
assert a['kind'].eq('min').all() and a.res.max()<1.e-6
assert (a.P<0).all() and (a.gamma>0).all()
assert (a.curv_u>0).all() and (a.curv_v>0).all()
assert set(a.side)=={'rich','poor'}
assert len(read('observations').query("series=='Ni290'"))==36
assert len(get('theta_Ni'))==36 and len(get('theta_Co'))==8
assert len(get('Gallego_Ni'))==6
assert len(get('centres'))==2
p=get('P_detail')
assert np.isclose(p.groupby('system').distance.mean().mean(),17.424651)
assert p.hit5.sum()==0
assert (get('paired_by_system').diff_vs_Gallego<0).sum()==6
print('All regression and consistency checks passed.')
