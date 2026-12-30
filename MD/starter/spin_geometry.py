"""Candidate coordinates for one assigned cage. All vectors must use consistent PBC images.
These functions do not assign binary labels or select sites.
"""
import numpy as np

def _xyz(P,n=None):
    a=np.asarray(P,dtype=float)
    if a.ndim!=2 or a.shape[1]!=3 or len(a)<3 or (n is not None and len(a)!=n) or not np.isfinite(a).all():
        raise ValueError("Expected a finite (n,3) array, n>=3")
    return a

def ring_twist(ring1,ring2,reference="eclipsed",min_order=0.,axis=None):
    """Offset of ring2 relative to ring1 in radians around the directed 1->2 axis.
    n=3 for triangular faces, n=5 for the two belts of an icosahedral cage.
    Axes are unoriented lines. Supply an optional direction, e.g. the line through two poles.
    The caller must enforce consistent assignments, non-overlap and geometric tolerances.
    """
    R=_xyz(ring1); n=len(R); S=_xyz(ring2,n)
    if reference not in ("eclipsed","staggered") or not (0.<=min_order<=1.):
        raise ValueError("bad reference or min_order")
    ctr=np.array([R.mean(axis=0),S.mean(axis=0)])
    d=ctr[1]-ctr[0]
    z=d.copy() if axis is None else np.array(axis,float,copy=True)
    if z.shape!=(3,) or not np.isfinite(z).all() or not np.linalg.norm(z)>0:
        raise ValueError("undefined axis")
    z/=np.linalg.norm(z)
    scale=max(np.linalg.norm(R-ctr[0],axis=1).max(), np.linalg.norm(S-ctr[1],axis=1).max())
    if scale<=0 or abs(z@d)<1.e-9*scale:
        raise ValueError("coincident, collapsed or unordered rings")
    if z@d<0:z=-z
    x=np.eye(3)[np.argmin(abs(z))]
    x-=z*(z@x);x/=np.linalg.norm(x)
    y=np.cross(z,x)
    def harmonic(P):
        P=P-P.mean(axis=0)
        yx=P@x+1j*(P@y)
        if min(np.abs(yx))<=1.e-10*scale: raise ValueError("undefined projected angle")
        return ((yx/np.abs(yx))**n).mean()
    a,b=harmonic(R),harmonic(S)
    amp=np.clip([abs(a),abs(b)],0.,1.)
    u=b*a.conjugate()*(1 if reference=="eclipsed" else -1)
    valid=bool(np.min(amp)>=max(min_order,1.e-10))
    return dict(theta=float(np.angle(u)/n) if valid else np.nan,quality=amp,
                sin_phase=float(u.imag/abs(u)) if valid else np.nan,valid=valid,
                period=2*np.pi/n)

def odd_coordinate(displacements,weights):
    """Dimensionless normalized triple product of 3 weighted neighbor-vector means.
    displacements[j] points from center to j. weights[j,h]>=0 from radial or chemical channels.
    Zero is the correct value for a symmetric shell, not a binary state.
    """
    d=_xyz(displacements)
    W=np.asarray(weights,float)
    if W.shape!=(len(d),3) or not np.isfinite(W).all() or np.any(W<0):
        raise ValueError("need nonnegative finite weights of shape (n,3)")
    norm=np.linalg.norm(d,axis=1)
    if np.any(norm==0):raise ValueError("zero bond length")
    total=W.sum(axis=0)
    if min(total)<=0:raise ValueError("empty channel")
    V=(W/total).T@(d/norm[:,None])
    return dict(value=float(np.linalg.det(V)),lengths=np.linalg.norm(V,axis=1))

def cage_overlap(ids,other):
    """Jaccard similarity of two sets of distinct neighbor IDs."""
    a,b=set(ids),set(other)
    if not (a or b):return np.nan
    return len(a&b)/len(a|b)

def transition_counts(labels,segment,lag=1):
    """Counts within continuous cage segments. State 0 means unassigned.
    Endpoints must be assigned. Gaps inside an episode may represent transition paths.
    Use a NEW segment id after every gap due to data loss or neighbor-cage change.
    """
    s=np.asarray(labels);g=np.asarray(segment)
    if (s.ndim!=1 or g.shape!=s.shape or not np.all(np.isin(s,(-1,0,1)))
        or not isinstance(lag,(int,np.integer)) or lag<1):
        raise ValueError("invalid states, segment ids or lag")
    if len(s)<=lag:return np.zeros((2,2),dtype=np.int64)
    episode=np.cumsum(np.r_[True,g[1:]!=g[:-1]])
    valid=(episode[lag:]==episode[:-lag]) & (s[lag:]!=0) & (s[:-lag]!=0)
    edges=2*(s[:-lag][valid]==1).astype(int)+(s[lag:][valid]==1).astype(int)
    return np.bincount(edges,minlength=4).reshape(2,2)
