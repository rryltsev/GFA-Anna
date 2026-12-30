"""Historical solvers, isolated from the W implementation. Only for the two pilot systems."""
from audit import R,M,here,sys,np,pd,m,Problem,props
sys.path.insert(0,str(here/'prior'))
from solve import Therm,Eq,System,tri,starts
import equations
def earlier(s):
    equations.spec['r_pm'].update(R)
    equations.hdict.update(M)
    data=System(s)
    obj=Problem(props,s)
    z=[a for a in obj.sectors(400) if a['mode']=='alpha']
    p={'Walpha':np.stack([m.parse(a['at']) for a in sorted(z,key=lambda x:x['P'])[:2]])}
    logs=[]
    for model,t in [('A0',0),('F',1300),('F2',1300),('F',1600),('F2',1600)]:
        name=model if not t else model+'_'+str(t)
        solutions=[]
        for seeds in (starts(20),np.vstack([tri(90,.436),np.random.default_rng(1673).dirichlet([.4]*3,2400)])):
            candidates=[]
            for i in range(3):
                q=Therm(data,model,i,t) if t else Eq(data,'A0',i)
                for x in q.solve(seeds):
                    info=q.diag(x) if t else q.diagnose(x)
                    if info['accepted']:candidates.append((info,x))
            candidates.sort(key=lambda item:item[0]['P'])
            solutions.append(np.array([x for _,x in candidates[:2]]))
        valid=solutions[0].shape==solutions[1].shape and np.allclose(*solutions,atol=1.e-6,rtol=0)
        if valid and len(solutions[1]):p[name]=solutions[1]
        for rank,(info,x) in enumerate(candidates,1):
            logs.append(dict(system=s,method=name,rank=rank,consistent_top2=valid,at=m.fmt(x),P=info['P'],
                             residual=info['res'],path_check=info.get('path_ok',None)))
    return p,logs
