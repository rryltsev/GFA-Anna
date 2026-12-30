"""Fast first 209 Ward features on a ternary composition simplex."""
from collections import defaultdict
import csv
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, QhullError, cKDTree

W = Path(__file__).resolve().parents[2] / 'ward2018'
if str(W) not in sys.path:
    sys.path.insert(0, str(W))
import packing
from extract_refs import solve

DATA = W / 'embedded'
ELEMENTS = pd.read_csv(DATA/'elements.csv', index_col=0, float_precision='round_trip')
COLUMNS = tuple(pd.read_csv(DATA/'attributes.csv').attribute.iloc[:209])
assert list(ELEMENTS) == [c[5:] for c in COLUMNS[6:192:6]]
MAG = next((W/'reference').glob('magpie-02d83afa*.zip'))
with ZipFile(MAG) as z:
    lines = z.read(next(k for k in z.namelist() if k.endswith('/lookup-data/OxidationStates.table'))).decode().splitlines()
OX = {s: tuple(map(int, row.split())) for s, row in zip(ELEMENTS.index, lines)}
BATCH = 8192


@lru_cache(None)
def fingerprint():
    h = sha256()
    for path in (Path(__file__), W/'packing.py', W/'extract_refs.py', DATA/'attributes.csv',
                 DATA/'elements.csv', DATA/'phases.csv', MAG):
        with path.open('rb') as f:
            for block in iter(lambda: f.read(2**20), b''):
                h.update(block)
    return h.hexdigest()


def array_hash(x):
    return sha256(np.ascontiguousarray(x, dtype='<f8')).hexdigest()


@lru_cache(None)
def phases():
    by = defaultdict(list)
    with (DATA/'phases.csv').open(encoding='utf8', newline='') as f:
        for row in csv.DictReader(f):
            symbols = tuple(row['elements'].split('|'))
            fr = tuple(map(float, row['fractions'].split('|')))
            by[frozenset(symbols)].append((symbols, fr, float(row['delta_e'])))
    return by


@lru_cache(maxsize=256)
def hull(names):
    rows = [r for k in (1,2,3) for g in combinations(names,k)
            for r in phases().get(frozenset(g), ())]
    A = np.array([[dict(zip(el,fr)).get(e,0.) for e in names] for el,fr,_ in rows])
    E = np.array([r[2] for r in rows])
    xyz = np.column_stack([A[:,:2], E])
    if len(E) == 3:
        return A,E,[(A, np.linalg.inv(A), E, False)]
    try:
        ch = ConvexHull(xyz)
    except QhullError:
        return A,E,[]
    faces = []
    for simplex, eq in zip(ch.simplices, ch.equations):
        if eq[2] >= -1.e-12:
            continue
        T = A[simplex]
        # An optimal plane supporting >3 phases can have many optimal mixtures.
        coplanar = (np.abs(xyz @ eq[:3] + eq[3]) < 1.e-10).sum() > 3
        if abs(np.linalg.det(T)) > 1.e-12:
            faces.append((T, np.linalg.inv(T), E[simplex], coplanar))
    return A,E,faces


def gclp(names, X, *, details=False):
    """Hull facets in (x1,x2,energy). Uses the same active set threshold as solve()."""
    A,E,faces = hull(names)
    n = len(X)
    out = np.empty((n,5))
    covered = np.zeros(n,bool)
    ambiguous = np.zeros(n,bool)
    for T, inv, energies, degenerate in faces:
        wt = X @ inv
        inside = (wt >= -1.e-11).all(axis=1)
        if degenerate:
            ambiguous |= inside
            continue
        ix = np.nonzero(inside & ~covered)[0]
        if not len(ix):
            continue
        covered[ix] = True
        y = wt[ix]
        ambiguous[ix] |= (abs(y - 1.e-6) < 1.e-11).any(axis=1)
        active = y > 1.e-6
        d = np.linalg.norm(X[ix,None,:] - T, axis=2)
        count = active.sum(axis=1)
        out[ix,0] = y @ energies
        out[ix,1] = count
        out[ix,2] = np.where(active,d,np.inf).min(axis=1)
        out[ix,3] = (d*active).sum(axis=1)/count
        z = np.where(active,y,1.)
        out[ix,4] = (z*np.log(z)).sum(axis=1)
    fallback = np.flatnonzero(~covered | ambiguous)
    for i in fallback:
        out[i] = solve(names, X[i], phases())
    if details:
        return out, len(fallback)
    return out


@lru_cache(maxsize=256)
def tree(names):
    order = np.argsort(ELEMENTS.loc[list(names),'Number'].to_numpy())
    radii = np.asarray([packing.rad[names[j]] for j in order])
    cl = packing.clusters(tuple(radii))
    return order, radii, cKDTree(cl) if len(cl) else None


def ape(names,X):
    order, radii, lookup = tree(names)
    x = X[:,order]
    ans = np.empty((len(X),5))
    if lookup is None:
        ans[:,:3] = 1000.
    elif lookup.n < 2:
        ans[:,:3] = np.nan
    else:
        k = min(5,lookup.n)
        ds = lookup.query(x,k=k,workers=1)[0]
        for i,n in enumerate((1,3,5)):
            ans[:,i] = ds[:,:min(n,k-1)].mean(axis=1)
    # Search nearest well-packed coordination independently at each central radius.
    q = packing.ratio[:-1]
    target = radii[None,:] / (x @ radii)[:,None]
    j = np.searchsorted(q,target).clip(1,len(q)-1)
    low = q[j-1]/target
    high = q[j]/target
    best = np.where(abs(low-1) <= abs(high-1),low,high)
    ans[:,3] = (x*best).sum(axis=1)
    ans[:,4] = (x*abs(1-best)).sum(axis=1)
    return ans


def base_features(names,x,out):
    values = ELEMENTS.loc[list(names)].to_numpy()
    if not np.isfinite(values).all():
        raise ValueError(f'Missing Ward table data for {names}')
    out[:,0] = len(names)
    for i,p in enumerate((2,3,5,7,10),1):
        out[:,i] = np.linalg.norm(x,ord=p,axis=1)
    # Keep exact ties and the literal float64 input, as in extract_refs.features.
    ties = x == x.max(axis=1)[:,None]
    avg = x @ values
    dev = np.zeros_like(avg)
    for i,v in enumerate(values):
        dev += x[:,i,None]*np.abs(avg-v)
    t = out[:,6:192].reshape(len(x),31,6)
    t[:,:,0] = avg
    t[:,:,1] = np.ptp(values,axis=0)
    t[:,:,2] = dev
    t[:,:,3] = values.max(axis=0)
    t[:,:,4] = values.min(axis=0)
    t[:,:,5] = (ties @ values) / ties.sum(axis=1)[:,None]
    v = avg[:,8:12]
    out[:,192:196] = v / v.sum(axis=1)[:,None]
    ionic = np.zeros(len(x),bool)
    if len(names)>1:
        for states in product(*(OX[e] for e in names)):
            if min(states)<=0<=max(states):
                ionic |= abs(x @ states)<1.e-6
    out[:,196] = ionic
    en = values[:,7]
    ic = 1 - np.exp(-.25*(en[:,None]-en[None,:])**2)
    out[:,197] = ic.max()
    out[:,198] = ((x @ ic)*x).sum(axis=1)


def checked(system,X):
    names = tuple(system.split('-'))
    x = np.asarray(X,dtype=np.float64,order='C')
    if len(names)!=3 or len(set(names))!=3 or not set(names)<=set(ELEMENTS.index):
        raise ValueError(f'Expected three distinct known element symbols, got {system}')
    if x.ndim!=2 or x.shape[1]!=3 or not np.isfinite(x).all() or (x<0).any() or (abs(x.sum(axis=1)-1)>1.e-10).any():
        raise ValueError('Expected finite nonnegative ternary fractions with unit sum')
    return names,x


def compact(system,X,*,details=False):
    names,x = checked(system,X)
    out = np.empty((len(x),10))
    fallback = 0
    for start in range(0,len(x),BATCH):
        sl = slice(start,start+BATCH)
        out[sl,:5], n = gclp(names,x[sl],details=True)
        fallback += n
        out[sl,5:] = ape(names,x[sl])
    # On edges the composition has only one or two constituents.
    if (x==0).any():
        pattern = (x>0) @ np.array([1,2,4])
        for bits in range(1,7):
            ix = np.nonzero(pattern==bits)[0]
            if len(ix):
                cols = [i for i in range(3) if bits & (1<<i)]
                out[ix,5:] = ape(tuple(names[i] for i in cols), x[ix][:,cols])
    return (out,fallback) if details else out


def features(system,X,*,cache=None):
    """Return float64 (len(X),209), in COLUMNS order. X follows system.split('-').
    Set cache to the build.py output folder to read an optional coordinate-bound cache.
    """
    names,x = checked(system,X)
    out = np.empty((len(x),209))
    tail = None
    if cache is not None:
        path = Path(cache)/f'{system}_{isqrt(len(x))}.npz'
        if path.is_file():
            with np.load(path,allow_pickle=False) as data:
                if (str(data['system'])==system and str(data['coordinates_sha256'])==array_hash(x)
                        and str(data['inputs_sha256'])==fingerprint()):
                    tail = data['tail']
                    if tail.shape!=(len(x),10) or array_hash(tail)!=str(data['tail_sha256']):
                        raise ValueError(f'Invalid cache contents: {path}')
    if tail is None:
        tail = compact(system,x)
    out[:,199:] = tail
    for start in range(0,len(x),BATCH):
        sl = slice(start,start+BATCH)
        base_features(names,x[sl],out[sl])
    if (x==0).any():
        pattern = (x>0) @ np.array([1,2,4])
        for bits in range(1,7):
            ix = np.nonzero(pattern==bits)[0]
            if len(ix):
                cols = [i for i in range(3) if bits & (1<<i)]
                rows = out[ix]
                base_features(tuple(names[i] for i in cols), x[ix][:,cols], rows)
                out[ix] = rows
    return out
