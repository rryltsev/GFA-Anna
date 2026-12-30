"""The two local circumcentres for three fixed stoichiometries in Zr/Ni/Al order."""
from pilot import *
Y=np.array([[5,4,1],[6,1,2],[2,1,0]],dtype=float)
Y=Y/Y.sum(axis=1)[:,None]
s='Zr-Ni-Al'
g=read('observations').query("series=='Ni290'")
D=np.array([-1 if x.startswith('<') else float(x) for x in g.D])
rows=[]
for label,r in [('A0',System(s).r),('euclid',np.ones(3))]:
    # Two equations for the differences of squared distances plus mass balance.
    A=np.vstack([2*np.diff(Y*r,axis=0),np.ones(3)])
    b=np.r_[np.diff((Y*Y)@r),1.]
    c=np.linalg.solve(A,b)
    weights=np.linalg.solve(Y.T,c)
    assert min(weights)>0 and min(c)>0 and abs(c.sum()-1)<1.e-13
    costs=((Y-c)**2)@r
    assert np.ptp(costs)<1.e-11
    rows.append(dict(mode=label,at=fmt(c),Zr5Ni4Al=weights[0],Zr6NiAl2=weights[1],Zr2Ni=weights[2],
                     **metric(c[None,:],g,D)))
write('centres',rows)
print(pd.DataFrame(rows).round(6).to_string(index=False))
