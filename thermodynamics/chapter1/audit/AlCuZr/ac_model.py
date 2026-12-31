"""Al-Cu-Zr, AC-T3. Direct, local implementation of tangent-plane tests.

Order Al, Cu, Zr, all energies J/mol of atoms relative to each element's
GHSER(T). Only Python 3.11+ and numpy. No remote input and no MD submission.
See README.md, SOURCES.md and input/ for scope, assumptions and data provenance.
"""
from math import log, factorial as fact
from pathlib import Path
from hashlib import sha256
import csv
import numpy as np
from numpy.polynomial import Polynomial as Poly

ROOT = Path(__file__).resolve().parent
R = 8.314462618
PHASES = ('L', 'fcc', 'bcc', 'hcp')


def solutions(t, phase='L', mode='ac'):
    """SGTE unary differences + Zhou et al. 2017 Table 2 and Eqs 3-5.
    Interactions in order Al-Cu, Al-Zr, Cu-Zr. Ternary interpolation as in AC-T2.
    """
    assert 1358 < complex(t).real < 2128
    if phase == 'L':
        u = [10482.370 - 11.253927*t + 1.230622e28/t**9,
             13495.481 - 9.922344*t - 3.64167e29/t**9,
             18147.69 - 9.080812*t + 1.6275e-22*t**7]
        lt = t*np.log(t)
        k = ([-67094 + 8.555*t, 32148 - 7.118*t, 5915 - 5.889*t, -7290 + 5.5*t],
             [-184478 + 50.033*t, -20276.5 + 7.3515*t, 48183.91 - 10.623*t],
             [-140638.6 + 444.1606*t - 51.3121*lt, -22066.2 + 84.9923*t - 9.6125*lt,
              56633.154 - 307.3817*t + 36.8512*lt, -22368.7 + 119.5438*t - 13.6488*lt])
        d = [-417439.6 + 100.2335*t, 150013.2, 0.]
        if mode == 'literal_sum':
            d = [sum(d)]*3
        elif mode == 'binary':
            d = [0.]*3
        else:
            assert mode == 'ac'
    elif phase == 'fcc':
        u = [0., 0., 7600 - 0.9*t]
        k = ([-53520 + 2*t, 39005 - 2.368*t, 1210], [-140764.2 + 24.1562*t], [8254.8])
        d = [0.]*3
    elif phase == 'bcc':
        gbcczr = (-525.539 + 124.9457*t - 25.607406*t*log(t) - 3.40084e-4*t**2
                  - 9.729e-9*t**3 + 25233/t - 7.6143e-11*t**4)
        ghserzr = -7827.595 + 125.64905*t - 24.1618*t*log(t) - 0.00437791*t**2 + 34971/t
        u = [10083 - 4.813*t, 4017 - 1.255*t, gbcczr - ghserzr]
        k = ([-73537 + 3.98*t, 51696 - 12*t], [-151558.7 + 26.0905*t, -32447.9, 20000],
             [357 - 5.5499*t])
        d = [119787.7, 699876.7, -149956.6]
    elif phase == 'hcp':
        u = [5481 - 1.8*t, 600 + .2*t, 0.]
        k = ([0.], [-153421.2 + 40.4493*t, 12154.7, 50000], [-52576.6 + 70.9696*t])
        d = [0.]*3
    else:
        raise ValueError(phase)
    return np.array(u), k, np.array(d)


def ex(x, k, d):
    """Array of molar excess energies; polynomial at fixed T."""
    a,c,z = np.moveaxis(x, -1, 0)
    val = a*c*z*(a*d[0]+c*d[1]+z*d[2])
    for i,j,p in ((a,c,k[0]),(a,z,k[1]),(c,z,k[2])):
        val = val + i*j*np.polynomial.polynomial.polyval(i-j,p)
    return val


def chemical(x,t,mode='ac'):
    """Analytic partial molar G by unrestricted derivatives then projection."""
    u,k,d = solutions(t,'L',mode)
    w = x.prod(1)
    a = x@d
    g = w*a
    q = (w*a)[:,None]/x + w[:,None]*d
    for i,j,p in ((0,1,k[0]),(0,2,k[1]),(1,2,k[2])):
        y = x[:,i]-x[:,j]
        p = Poly(p)
        h = x[:,i]*x[:,j]
        g += h*p(y)
        q[:,i] += x[:,j]*p(y)+h*p.deriv()(y)
        q[:,j] += x[:,i]*p(y)-h*p.deriv()(y)
    mu = u + R*t*np.log(x) + q + (g-(q*x).sum(1))[:,None]
    assert np.max(abs((x*mu).sum(1)-x@u-R*t*(x*np.log(x)).sum(1)-ex(x,k,d))) < 1.e-7
    return mu


def Hmix(x,t,mode='ac'):
    """Hmix from Gex. Use derivative by complex step with respect to T only."""
    _,k,d = solutions(t+1e-15j,'L',mode)
    z = ex(x,k,d)
    return (z.real-t*z.imag/1.e-15)/1000


def intermetallics(t, printed_entropy=False):
    """Zhou et al. Table 2 pp. 49-50; Eqs 6, 7 p. 57.
    Each solid is either a point or one binary sublattice.
    y=1 first element on mixed sublattice, y=0 second. Formula units before /N.
    """
    lt=t*log(t)
    a1=-88030.8-58.178*t+8.8*lt
    a2=-150858-78.7589*t+13.251*lt
    a3=-182476-89.2872*t+15.576*lt
    a32=-243045-134.8002*t+21.645*lt
    a45=-336727.1-293.7755*t+39.6*lt
    a34=-277084.9-213.3937*t+30.8*lt
    a23=-187717-155.8703*t+22*lt
    a35=-282402.4-252.0107*t+35.2*lt
    a12=-104004-88.9112*t+13.2*lt
    a13=-110728-116.1706*t+17.6*lt
    c1=-29672.1+1.7174*t
    c2=-34276.4-4.4265*t
    c12=-51135.3+12.8805*t
    c92=-103514.6-4.5*t
    c57=-182235+21.7236*t
    c107=-347872.9+100.0025*t
    alp=-13904.9-3*t
    out={}
    def point(name,n,g):
        x=np.array(n,dtype=float)/sum(n)
        out[name]=x,x,Poly([g/sum(n)]),0.
    def line(name,nA,nB,m,gA,gB,l0=0.,l1=0.,l2=0.):
        n=sum(nA)
        assert n==sum(nB)
        y=Poly([0.,1.])
        z=2*y-1
        p=(gA*y+gB*(1-y)+y*(1-y)*(l0+l1*z+l2*z*z))/n
        out[name]=np.array(nA)/n,np.array(nB)/n,p,m*R*t/n
    def az(name,a,b,*terms):
        line(name,(a,0,b),(0,a,b),a,*terms)

    # Ten Al-Zr and eight Cu-Zr compounds, including M3Zr (tau8) and tau5.
    az('AlZr',1,1,a1,c1+10000,10920.1-40.0104*t)
    az('Al2Zr',2,1,a2,c2+15000,-257301+100.1201*t,-19000)
    az('M3Zr',3,1,a3,-44941.1-2.6863*t+20000,0,-572978+21.964*t,442254.8+26.4001*t)
    az('Al3Zr2',3,2,a32,.25*c2+.25*c107+25000)
    az('Al4Zr5',4,5,a45,1.5*c1+.5*c57+45000,255951.1-150*t,-144050.2-150*t)
    az('Al3Zr4',3,4,a34,.5*c1+.5*c57+35000,-115951.1+150*t,-470952.3+150*t)
    # Exact coefficients preserving stoichiometry in place of printed 0.3333.
    az('Al2Zr3',2,3,a23,(c57+c12)/3+25000)
    az('Al3Zr5',3,5,a35,(c57+4*c12)/3+40000)
    az('AlZr2',1,2,a12,c12+15000,29325.1-25.1021*t)
    az('AlZr3',1,3,a13,c12+20000,-21988.9)
    line('Cu9Zr2',(2,9,0),(0,9,2),-2 if printed_entropy else 2,2/.23*alp+55000,c92)
    az('Cu51Zr14',51,14,14*a3+325000,-661977-66.69*t,-2000201.2,1000155.4)
    az('Cu8Zr3',8,3,2*a3+a2+55000,-131178.7-4.8278*t)
    az('Cu2Zr',2,1,a2+15000,c2)
    az('Cu10Zr7',10,7,3*a32+a1+85000,c107)
    az('CuZr',1,1,a1+10000,c1,-20101.2)
    az('Cu5Zr7',5,7,a34+a23+60000,c57)
    az('CuZr2',1,2,a12+15000,c12,-15889.1,9988.5)
    # Additional ternary phases.
    az('tau3',1,1,a1+10000,c1+10000,-45540.8-19.9857*t)
    az('tau7',12,1,a3+65000,.5*c92+65000,-1090120.2,-81924.2+300.0011*t,1002142.4)
    point('tau1',(14,71,15),-3673010.1+998.9112*t)
    point('tau2',(3,6,16),-353590.2-169.8597*t)
    point('tau4',(1,2,1),-193921+40.1002*t)
    point('tau6',(3,4,1),-261134.3-5.0013*t)
    point('tau9',(68,15,17),-3914083.4+470.9891*t)
    point('tau11',(13,79,8),-1017161.1-643.1121*t)
    # Nine Al-Cu phases. For gamma1,2 the printed stoichiometry is used.
    gbAl,gbCu,_=solutions(t,'bcc')[0]
    line('theta',(3,0,0),(2,1,0),1,3*gbAl,-48361+8*t,2211)
    line('eta1',(1,1,0),(0,2,0),1,-39431+1.9*t,4770+9*t,0,43168-18.5*t)
    point('eta2',(.48,.52,0),-20987+1.62*t)
    line('eps2',(1,1,0),(0,2,0),1,-40326+4.1*t,14850+30.1*t,-56870-55*t)
    line('zeta',(9,11,0),(0,20,0),9,-424720+20*t,20*gbCu,0,-413300+100*t)
    point('delta1',(5,8,0),-278450+5.2*t)
    line('gamma1',(16,10,0),(0,26,0),16,-94322.4+389.508*t,2600,-1613680-708*t,-1585780-100*t)
    line('gamma2',(16,10,0),(0,26,0),16,-94322.4+389.508*t,2600,-1451526.6-859.628*t,-1516652.4-92*t)
    point('alpha2',(.23,.77,0),alp)
    assert len(out)==35
    return out


def line_min(phase,mu):
    """Global line minimum at endpoints or derivative roots.
    G''(y)*y*(1-y) is a polynomial. Between its zeros G' is monotone.
    """
    xA,xB,p,k = phase
    v0=mu@xB
    m=mu@(xA-xB)
    if k == 0:
        return p(0)-v0,np.zeros(len(mu))
    cand=[np.zeros(len(mu)),np.ones(len(mu))]
    if k>0:
        y=Poly([0.,1.])
        roots=(p.deriv(2)*y*(1-y)+k).roots()
        edges=[0.]+sorted(r.real for r in roots if abs(r.imag)<1e-8 and 0<r.real<1)+[1.]
        dp=p.deriv()
        for left,right in zip(edges,edges[1:]):
            mid=(left+right)*.5
            if p.deriv(2)(mid)*mid*(1-mid)+k < 0:
                continue
            l=np.full(len(mu),left)
            r=np.full(len(mu),right)
            for _ in range(53):
                b=.5*(l+r)
                side=(dp(b)+k*np.log(np.maximum(b,1e-300)/np.maximum(1-b,1e-300))>m)
                r=np.where(side,b,r)
                l=np.where(side,l,b)
            cand.append((l+r)*.5)
    else:
        assert p.degree() <= 1 or np.max(abs(p.coef[2:]))==0
    y=np.array(cand)
    vals=p(y)-v0-y*m+k*(y*np.log(np.maximum(y,1e-300))+
                         (1-y)*np.log(np.maximum(1-y,1e-300)))
    i=np.argmin(vals,axis=0),np.arange(len(mu))
    return vals[i],y[i]


# Degree-5 Bernstein control lattice on any two-dimensional simplex.
# The RK excess has total degree <=5. Ideal entropy is bounded below by
# its tangent at the triangle centroid. Conditional on the supplied model,
# this bounds all competing homogeneous solutions, including L/L separation.
D=5
ijk=np.array([(i,j,D-i-j) for i in range(D+1) for j in range(D+1-i)])
bary=ijk/D
basis=np.prod(bary[:,None,:]**ijk[None,:,:],axis=-1)
basis*=np.array([fact(D)/(fact(i)*fact(j)*fact(k)) for i,j,k in ijk])
inv=np.linalg.inv(basis)
assert np.linalg.cond(basis)<100
children=np.array([[[2,0,0],[1,1,0],[1,0,1]],
                   [[1,1,0],[0,2,0],[0,1,1]],
                   [[1,0,1],[0,1,1],[0,0,2]],
                   [[1,1,0],[1,0,1],[0,1,1]]],dtype=float)/2.


def bound_solution(t,phase,mu,mode='ac',tol=2e-5):
    """Minimize Gphase-y*mu on whole triangle with a posteriori bounds.
    Return a feasible upper value, its point and the max subdivision depth.
    Absolute gap <=tol J/mol. Float64, includes a numerical margin.
    """
    u,k,d=solutions(t,phase,mode)
    n=len(mu)
    best=np.full(n,np.inf)
    zs=np.zeros((n,3))
    idx=np.arange(n)
    tris=np.repeat(np.eye(3)[None,:,:],n,axis=0)
    for level in range(44):
        coords=bary@tris
        gex=ex(coords,k,d)
        logmean=np.log(tris.mean(axis=1))
        b=coords@(u-mu[idx]+R*t*logmean)[:,:,None]
        lower=(gex@inv.T+b[:,:,0]).min(axis=1)-1e-7
        probe=gex+(coords*(u-mu[idx])[:,None,:]).sum(axis=-1)
        probe+=R*t*(coords*np.log(np.maximum(coords,1e-300))).sum(axis=-1)
        local=probe.min(axis=1)
        prev=best.copy()
        np.minimum.at(best,idx,local)
        win=(local==best[idx]) & (local<prev[idx])
        zs[idx[win]]=coords[win,probe[win].argmin(axis=1)]
        assert np.max(lower-local)<1.e-7
        keep=lower<best[idx]-tol
        if not np.any(keep):
            return best,zs,level
        tris=(children[None,:,:,:]@tris[keep,None,:,:]).reshape(-1,3,3)
        idx=np.repeat(idx[keep],4)
    raise ArithmeticError(('insufficient depth',phase,level,len(idx),np.min(lower)))


def sweep(x,t,mode='ac',tol=2e-5):
    x=x/x.sum(axis=1)[:,None]
    mu=chemical(x,t,mode)
    minima={}
    points={}
    for name,phase in intermetallics(t).items():
        minima[name],y=line_min(phase,mu)
        points[name]=phase[1]+y[:,None]*(phase[0]-phase[1])
    for name in PHASES:
        minima[name],points[name],depth=bound_solution(t,name,mu,mode,tol)
    alt=line_min(intermetallics(t,True)['Cu9Zr2'],mu)[0]
    assert np.min(alt-minima['Cu9Zr2'])>-1.e-7
    return minima,points,alt


def load():
    def read(file,digest):
        p=ROOT/'input'/file
        bytestring=p.read_bytes()
        canon=bytestring.replace(b'\r\n',b'\n')
        if file=='steps.csv':canon=canon.replace(b'\n',b'\r\n')
        if sha256(canon).hexdigest()!=digest:
            raise ValueError(f'Wrong input file {p}')
        with p.open(encoding='utf-8-sig',newline='') as f:
            return list(csv.DictReader(f))
    s=read('steps.csv','a3234b9bcea5f88a380a17e4cd31159ef02a1d8d0579a8a5ab757bbbbf64a8fc')
    p=read('r03.csv','2770a56e1a6fff4464dc0d6f3ac0154a28fc7bc141fb5d168311fb26b338f3cb')
    steps={r['code']:r for r in s if r['flag']=='pending_phase'}
    before={r['id']:r for r in p}
    assert len(s)==97 and len(steps)==len(before)==87 and steps.keys()==before.keys()
    x=np.array([[float(r['x_'+a]) for a in ('Al','Cu','Zr')] for r in steps.values()])
    y=np.array([[int(r['N_'+a]) for a in ('Al','Cu','Zr')] for r in steps.values()])/800
    assert np.max(abs(x.sum(1)-1))<1e-9 and np.max(abs(y.sum(1)-1))<1e-9
    assert np.max(abs(Hmix(x,1485)-[float(r['C3_1485']) for r in steps.values()]))<1.e-6
    return steps,before,x,y
