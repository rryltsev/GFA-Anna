"""Label-free physics engine for ternary metallic glasses.

All vectors use the explicit element order and atomic fractions. Equiatomic
mixing heats must be in kJ/mol. No data, model or filesystem is initialized on
import. The only entry point with disk IO is the optional predict_cached().
"""
import hashlib
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.special import xlogy
from engine.scalar import Problem, triangle


def _validate(points):
    x = np.asarray(points, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or not len(x):
        raise ValueError("Expected nonempty N x 3 array in model['elements'] order")
    if not np.isfinite(x).all() or x.min() < 0 or abs(x.sum(1)-1).max() > 1.e-8:
        raise ValueError('Use nonnegative, finite atomic fractions summing to 1')
    return x


def _inputs(elements, radii, heats, phases, prior, free_energy, grid_n):
    e = list(elements.split('-') if isinstance(elements, str) else elements)
    if len(e) != 3 or len(set(e)) != 3 or not all(isinstance(s, str) and s and '-' not in s for s in e):
        raise ValueError('Specify three distinct element symbols')
    if not isinstance(grid_n, int) or grid_n < 4:
        raise ValueError('Invalid grid resolution')

    def finite(v):
        return float(v) if v is not None and np.isfinite(float(v)) else None

    r = [finite(radii.get(i)) for i in e]
    if any(x is not None and x <= 0 for x in r):
        raise ValueError('Atomic radii must be positive')
    h = []
    for i, j in combinations(e, 2):
        keys = [(i, j), (j, i), frozenset((i, j)), i+'-'+j, j+'-'+i]
        vals = {finite(heats[k]) for k in keys if k in heats} - {None}
        if len(vals) > 1:
            raise ValueError(f'Conflicting values for {i}-{j}')
        h.append(next(iter(vals), None))
    y = None
    if phases is not None:
        a = _validate(phases)
        y = np.unique(np.round(np.vstack((np.eye(3), a)), 13), axis=0).tolist()
        if len(y) <= 3:
            raise ValueError('A phase set must contain compounds')
    args = dict(algorithm='phys-1.1', elements=e, radii=r, heats=h, phases=y,
                prior=bool(prior), free_energy=bool(free_energy), grid_n=grid_n)
    args['cache_key'] = hashlib.sha256(json.dumps(args, sort_keys=True, allow_nan=False).encode()).hexdigest()
    return args


def _record_h(m, r, H, negative):
    name = 'Hneg' if negative else 'H'
    a = np.maximum(-H, 0.) if negative else np.abs(H)
    K = np.sqrt(a*abs(r[:, None]-r))
    log, pts = [], []
    for i in np.argsort(r)[[0, 2]]:
        row = dict(host=m['elements'][i], status='zero_interaction')
        if K[i].sum() > 0:
            t = float(np.linalg.norm(a[i])/a[i].max())
            x = (t*np.eye(3)[i]+K[i]/K[i].sum())/(1+t)
            row.update(at_frac=x.tolist(), a=t, status='boundary')
            if min(x) > 1.e-8:
                pts.append(x.tolist())
                row['status'] = 'ok'
        log.append(row)
    m['centres'][name], m['details'][name] = pts, log
    m['status'][name] = ['no_interior', 'one_interior', 'ok'][len(pts)]


def _stationary(problem, T, ij, sign, power, start, coarse):
    """Direct adaptation of engine/scalar.py. Preserve its numerical checks."""
    if min(start) == 0:
        start = .999*start+.001*problem.o

    def grad(t):
        return problem.log_grad(problem.o+T@t)@T+power/t

    with np.errstate(all='ignore'):
        u = root(grad, start[ij]-problem.o[ij], tol=1.e-11).x
        c = problem.o+T@u
        if not (np.isfinite(c).all() and min(c)>0 and min(sign*u)>0 and problem.B(c)>0):
            return dict(status='not_inside')
        err = max(abs(grad(u)))
        score = problem.B(c)*u.prod()**power
        info = dict(at_frac=c.tolist(), P=-float(problem.B(c)), score=float(score),
                    residual=float(err) if np.isfinite(err) else None,
                    delta_grid=float(score-coarse), minimum_fraction=float(c.min()))
        if not err < 1.e-7:
            return dict(status='residual', **info)
        if not score+1.e-9 >= coarse:
            return dict(status='below_grid', **info)
        hes = np.array([(grad(u+d)-grad(u-d))/2.e-6 for d in np.eye(2)*1.e-6])
        if not np.isfinite(hes).all():
            return dict(status='nonfinite_hessian', **info)
        lm = float(np.linalg.eigvalsh((hes+hes.T)/2).max())
        return dict(status='ok' if lm < 0 else 'curvature', lambda_max=lm, **info)


def _sectors(m, problem):
    n = m['grid_n']
    grid = triangle(n)
    B = np.maximum(problem.B(grid), 0.)
    edge = grid.min(1) == 0
    for method in ['W', 'Wa']:
        m['details'][method] = []
    for k in range(3):
        ij = [i for i in range(3) if i != k]
        T = (np.eye(3)[ij]-np.eye(3)[k]).T
        a,b,d = (T.T@np.diag(problem.r)@T)[np.triu_indices(2)]
        alpha = (np.sqrt(a*d)-b)/(np.sqrt(a*d)+b)
        delta = grid[:, ij]-problem.o[ij]
        for sign in (1, -1):
            uv = np.prod(np.maximum(sign*delta, 0.), axis=-1)
            for method,power in [('Wa', alpha), ('W', 1/3)]:
                scores = B*uv**power
                l = np.argmax(scores)
                row = dict(ref=problem.elements[k], side='rich' if sign<0 else 'poor',
                           power=float(power), coarse=float(scores[l]), max_edge=float(scores[edge].max()))
                if scores[l] > 0:
                    try:
                        row.update(_stationary(problem, T, ij, sign, power, grid[l], scores[l]))
                    except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
                        row['status'] = type(exc).__name__
                else:
                    row['status'] = 'nonpositive_sector'
                m['details'][method].append(row)
    for name in ['W', 'Wa']:
        rows = m['details'][name]
        errors = [q for q in rows if q['status'] != 'ok']
        if not errors and len(rows)==6:
            for rank, row in enumerate(sorted(rows, key=lambda v: (v['P'], v['ref'], v['side'])), 1):
                row['rank'] = rank
                if rank <= 2:
                    m['centres'][name].append(row['at_frac'])
            m['status'][name] = 'ok'
        else:
            m['status'][name] = 'sector_failure:' + ','.join(sorted({q['status'] for q in errors}))
    if len(set(m['radii']))<3:
        m['status']['Wcompat'] = 'tied_radii'
    elif not m['centres']['Wa']:
        m['status']['Wcompat'] = 'alpha_failure'
    else:
        m['status']['Wcompat'] = m['status']['W']
        m['centres']['Wcompat'] = list(m['centres']['W'])


def _solve(m):
    e, r, h = m['elements'], m['radii'], m['heats']
    missing = ('missing_radius' if None in r else 'missing_heat' if None in h else '')
    methods = ['W', 'Wcompat', 'Wa', 'H', 'Hneg', 'fixed', 'equi']
    if m['prior']:
        methods += ['A0', 'A0rank2']
    if m['free_energy']:
        methods += ['F_1300','F2_1300','F_1600','F2_1600']
    if m['phases'] is not None:
        methods += ['W10', 'C0peaks']
    m.update(centres={k:[] for k in methods}, status={k:missing for k in methods}, details={})
    m['centres']['equi'] = [[1/3]*3]
    m['status']['equi'] = 'ok'
    if None not in r:
        if len(set(r))<3:
            for key in ['H','Hneg','fixed']:
                m['status'][key] = 'tied_radii'
        else:
            rank = np.argsort(np.argsort(r))
            m['centres']['fixed'] = np.array([[.30,.15,.55],[.55,.15,.30]])[:,rank].tolist()
            m['status']['fixed'] = 'ok'
    if not missing:
        props = dict(r_pm=dict(zip(e, r)), h_kJ_mol={a+'-'+b:v for (a,b),v in zip(combinations(e,2),h)})
        p = Problem(props, '-'.join(e))
        if len(set(r))==3:
            for negative in (False, True):
                _record_h(m, np.asarray(r), p.h, negative)
        if min(h) >= 0 or len(set(r))==1:
            for key in methods:
                if not m['status'][key]:
                    m['status'][key] = 'no_exothermic_pair' if min(h)>=0 else 'equal_radii'
        else:
            _sectors(m,p)
            if m['prior'] or m['free_energy']:
                from .phys_prior import add_roots
                add_roots(m,p)
    if m['phases'] is not None and None not in r:
        from .phys_phases import add_phases
        add_phases(m)
    return m


def predict_system(elements, radii, heats, phases=None, *, prior=False, free_energy=False, grid_n=400):
    """Pure prediction. Optional phases are N x 3 atomic fractions in elements order.

    A missing interaction yields a missing prediction, never an implicit zero.
    Hneg clips positive heats. Wcompat preserves joint W and Wa availability.
    """
    return _solve(_inputs(elements, radii, heats, phases, prior, free_energy, grid_n))


def predict_cached(elements, radii, heats, phases=None, *, cache_dir, prior=False, free_energy=False, grid_n=400):
    """Optional disk cache outside the pure prediction path."""
    import tempfile
    m = _inputs(elements, radii, heats, phases, prior, free_energy, grid_n)
    target = Path(cache_dir)/(m['cache_key']+'.json')
    if target.is_file():
        data = json.loads(target.read_text(encoding='utf8'))
        if not all(data.get(k)==v for k,v in m.items()):
            raise ValueError('Physics cache key mismatch')
        return data
    target.parent.mkdir(parents=True, exist_ok=True)
    data = _solve(m)
    with tempfile.NamedTemporaryFile('w', dir=target.parent, encoding='utf8', delete=False) as f:
        json.dump(data, f, ensure_ascii=False, allow_nan=False)
    Path(f.name).replace(target)
    return data


def score_compositions(points, model, *, elements=None):
    """Score rows in model['elements'] order, or reindex from a supplied order.

    All outputs use larger-is-better orientation. Geometric scores are minus
    TV in at.%, gradients plus1 ... minus3 use model order and atomic fractions.
    """
    X = _validate(points)
    if elements is not None:
        src = list(elements.split('-') if isinstance(elements, str) else elements)
        if len(src)!=3 or set(src)!=set(model['elements']):
            raise ValueError('Composition elements differ from model')
        X = X[:, [src.index(s) for s in model['elements']]]
    nan = np.full(len(X),np.nan)
    scores = dict(negMax=-X.max(1), entropy=-xlogy(X,X).sum(1), Inoue=np.zeros(len(X)),
                  negP=nan.copy(), negHR=nan.copy(), sigma=nan.copy(), delta=nan.copy())
    for j in range(3):
        scores[f'plus{j+1}'] = X[:,j].copy()
        scores[f'minus{j+1}'] = -X[:,j]
    if None not in model['heats']:
        a,b,c = model['heats']
        i,j,k = X.T
        scores['negHR'] = -4*(a*i*j+b*i*k+c*j*k)
    if None not in model['radii']:
        r = np.asarray(model['radii'], float)
        m,n,t = (X@np.stack((r,r*r,r**3)).T).T
        z = 1/.36
        scores['sigma'] = 3*(z-1)*(1-m*n/t)+(z*(z-1)-np.log(z))*(1-n**3/t**2)
        scores['delta'] = np.sqrt(np.sum(X*(1-r/m[:,None])**2, axis=1))
        scores['negP'] = scores['negHR']*scores['entropy']*scores['sigma']
    for key, centres in model['centres'].items():
        scores[key] = (-50*abs(X[:,None,:]-np.asarray(centres)).sum(2).min(1)
                       if len(centres) else nan.copy())
    if 'planes' in model:
        from .phys_phases import phase_scores
        scores.update(phase_scores(X, model))
    return scores


def w10_lower_bound(centres, leaders, fraction=.10):
    """Sharp TV lower bound in at.% with unconstrained products."""
    if not 0 < fraction < 1:
        raise ValueError('Invalid transformed fraction')
    P, L = _validate(centres), _validate(leaders)
    return float(100*np.maximum(L[:,None,:]-P/(1-fraction), 0).sum(2).min())
