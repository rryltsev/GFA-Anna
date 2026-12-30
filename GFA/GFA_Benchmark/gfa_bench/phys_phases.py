"""Label-free phase-based scores. Adapted from engine/model.py::Model (metric Q)."""
import re
import numpy as np
from scipy.spatial import ConvexHull, QhullError
from scipy.optimize import minimize


def phase_from_rows(elements, rows, *, mode='core'):
    """Convert engine/data/phases.csv-style dictionaries to atomic fractions.

    Pure elements are automatically added. Core and binary modes exclude
    'extra' rows. Availability of a full experimental phase inventory must be
    verified by a caller before applying this to an external system.
    """
    if mode not in ('core','binary','extended'):
        raise ValueError('Unknown phase list')
    formulas = list(elements)
    points = list(np.eye(3))
    for row in rows:
        refs = set(row['system'].split('-'))
        if not refs.issubset(elements) or (len(refs)==3 and mode=='binary'):
            continue
        if row['level']!='core' and mode!='extended':
            continue
        f = row['formula']
        tokens = re.findall(r'([A-Z][a-z]?)([0-9]*\.?[0-9]*)',f)
        atoms = {s:float(t or 1) for s,t in tokens}
        if (''.join(s+t for s,t in tokens)!=f or len(tokens)!=len(atoms)
                or set(atoms)!=refs or min(atoms.values())<=0):
            raise ValueError('Invalid phase formula: '+f)
        x = np.array([atoms.get(s,0.) for s in elements])
        y = x/x.sum()
        if not np.any(np.max(abs(np.asarray(points)-y),axis=1)<1.e-11):
            points.append(y)
            formulas.append(f)
    return formulas, np.asarray(points)


def _hull_calc(m):
    y = np.asarray(m['phases'])
    r = np.asarray(m['radii'])
    q = r/r.mean()
    gy = (y*y)@q
    hull = ConvexHull(np.c_[y[:,:2], gy])
    ok = hull.equations[:,2] < -1.e-10
    eq = hull.equations[ok]
    planes = -eq[:,[0,1,3]]/eq[:,2,None]
    m['planes'] = planes.tolist()
    peaks = []
    T = np.array([[1.,0.],[0.,1.],[-1.,-1.]])
    projected = np.vstack([2*T.T@np.diag(q), np.ones(3)])
    for tri,plane in zip(hull.simplices[ok],planes):
        x = np.linalg.solve(projected,np.r_[plane[:2],1])
        if min(x)<=1.e-8:
            continue
        costs = (y-x)**2@q
        active = np.where(abs(costs-costs.min())<1.e-8)[0]
        if not set(tri).issubset(active):
            continue
        if any(np.max(abs(x-p['at_frac']))<1.e-8 for p in peaks):
            continue
        if len(active)==3:
            w = np.linalg.solve(y[active].T,x)
            if w.min()<1.e-8:
                continue
        else:
            u = ConvexHull(y[active,:2]).equations
            if np.max(u[:,:2]@x[:2]+u[:,2])>=-1.e-8:
                continue
        b = float(np.max(planes[:,:2]@x[:2]+planes[:,2])-x**2@q)
        if abs(b-costs.min())>1.e-7:
            raise ValueError('C0 and B disagree at an interior peak')
        peaks.append(dict(status='ok', at_frac=x.tolist(), score=float(costs.min()),
                          active=active.tolist(), B=b))
    # Equal-height peaks occur in translated copies of the same triangle.
    # Break numerical ties in alphabetical element order without a label.
    canonical = np.argsort(m['elements'])
    return sorted(peaks, key=lambda row:(-round(row['score'],10),
                      tuple(round(row['at_frac'][j],10) for j in canonical)))


def phase_scores(X, m):
    y = np.asarray(m['phases'])
    r = np.asarray(m['radii'])
    q = r/r.mean()
    planes = np.asarray(m['planes'])
    gx = (X*X)@q
    return dict(C0=((y*y)@q-2*(X*q)@y.T).min(1)+gx,
                B=(X[:,:2]@planes[:,:2].T+planes[:,2]).max(1)-gx)


def redistribute(p,r,planes,f=.10):
    """Minimize over the two coordinates and epigraph of the product hull."""
    p = np.asarray(p)
    q = np.asarray(r)/np.mean(r)
    a = np.asarray(planes)
    T = np.array([[1.,0.],[0.,1.],[-1.,-1.]])

    def z(t):
        return (p-f*np.r_[t[:2],1-t[0]-t[1]])/(1-f)

    def func(t):
        return t[2]+((1-f)*(z(t)**2@q)-p**2@q)/f

    def jac(t):
        return np.r_[-2*(z(t)*q)@T,1.]

    M = np.vstack((np.c_[-a[:,:2],np.ones(len(a))],np.c_[T,np.zeros(3)],np.c_[-f*T,np.zeros(3)]))
    v = np.r_[-a[:,2],[0,0,1],p-[0,0,f]]
    t0 = np.r_[p[:2],np.max(a[:,:2]@p[:2]+a[:,2])]
    for tol,it in [(1.e-13,250),(1.e-10,600)]:
        sol = minimize(func,t0,jac=jac,method='SLSQP',
                       constraints=dict(type='ineq',fun=lambda t:M@t+v,jac=lambda t:M),
                       options=dict(ftol=tol,maxiter=it))
        if sol.success and np.min(M@sol.x+v)>-1.e-7:
            x = z(sol.x)
            return dict(status='ok' if min(x)>1.e-8 else 'boundary',
                        at_frac=x.tolist(), products=((p-(1-f)*x)/f).tolist(),
                        score=float(func(sol.x)), residual=float(max(0.,-np.min(M@sol.x+v))))
    return dict(status='solver_failed', message=str(sol.message))


def add_phases(m):
    try:
        peaks = _hull_calc(m)
    except (QhullError,ValueError,np.linalg.LinAlgError) as exc:
        m['status']['W10'] = m['status']['C0peaks'] = type(exc).__name__
        return
    m['details']['C0peaks'] = peaks
    top = [q['at_frac'] for q in peaks[:2]]
    m['centres']['C0peaks'] = top
    m['status']['C0peaks'] = ['no_interior','one_interior','ok'][len(top)]
    if len(m['centres']['W'])!=2:
        m['status']['W10'] = 'no_W'
        return
    results = [redistribute(p,m['radii'],m['planes']) for p in m['centres']['W']]
    m['details']['W10'] = results
    interior = [t['at_frac'] for t in results if t['status']=='ok']
    if any(t['status']=='solver_failed' for t in results):
        m['status']['W10'] = 'solver_failed'
        return
    m['centres']['W10'] = interior
    m['status']['W10'] = ['no_interior', 'one_interior', 'ok'][len(interior)]
