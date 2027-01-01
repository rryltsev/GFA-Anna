"""Production-window checks for local isotropic MTK runs.

Use fractional frames every 0.1 ps, thermodynamic samples every 0.01 ps and
H = (Epot + Ekin + p_external V)/N in eV/atom. The statistical tests, q6 links,
MSD and spatial-mode normalization follow chapter1/umt/qc. Structural alarms
are local review thresholds, not equilibrium phase assignments. A caller must
compare the returned counts with the requested composition and check replicas.
"""
import math

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def _blocks(x, target=None):
    """UMT initial monotone autocorrelation pairs and central block means."""
    n = len(x)
    mean = float(x.mean())
    stat = dict(mean=mean, sem=None, sem_2block=None, difference_halves=None,
                blocks=0, block_frames=0, g_frames=None, n_eff=None)
    if not np.ptp(x):
        return stat, ['constant']
    length = 1 << (2*n - 1).bit_length()
    fft = np.fft.rfft(x - mean, n=length)
    ac = np.fft.irfft(fft.real**2 + fft.imag**2, n=length)[:2*(n//4)]
    pairs = np.minimum.accumulate((ac/ac[0]).reshape(-1, 2).sum(axis=1))
    g = float(np.clip(2*pairs[pairs > 0].sum() - 1, 1, n))
    count = 2 * (n // (2*math.ceil(5*g)))
    width = n // count if count else 0
    stat.update(blocks=count, block_frames=width, g_frames=g, n_eff=n/g)
    if count < 8:
        return stat, ['short']
    start = (n - count*width)//2
    b = x[start:start + count*width].reshape(count, width).mean(axis=1)
    left, right = np.split(b, 2)
    delta = float(right.mean() - left.mean())
    se_diff = math.sqrt((left.var(ddof=1) + right.var(ddof=1)) / len(left))
    se1 = float(b.std(ddof=1) / math.sqrt(count))
    se2 = float(b.reshape(-1, 2).mean(axis=1).std(ddof=1) / math.sqrt(count/2))
    se = max(se1, se2)
    stat.update(sem=se1, sem_2block=se2, difference_halves=delta, difference_se=se_diff,
                drift_over_se=delta/se_diff if se_diff else None)
    flags = []
    if se == 0:
        flags.append('zero_block_variance')
    if abs(delta) > 3*se_diff:
        flags.append('drift')
    if target is not None:
        stat.update(target=target, offset_over_se=(mean-target)/se if se else None)
        if abs(mean-target) > 3*se:
            flags.append('off_target')
    return stat, flags


def _q6(directions):
    """Real l=6 spherical harmonic means, normalized by sqrt(4*pi/13)."""
    z = directions[..., 2]
    xy = directions[..., 0] + 1j*directions[..., 1]
    diagonal = np.ones_like(z)
    channels = []
    for m in range(7):
        if m:
            diagonal = -(2*m - 1)*xy*diagonal
        prev, value = 0, diagonal
        for ell in range(m + 1, 7):
            prev, value = value, ((2*ell - 1)*z*value - (ell + m - 1)*prev)/(ell - m)
        factor = math.sqrt((2 if m else 1)*math.factorial(6-m)/math.factorial(6+m))
        y = factor*value.mean(axis=1)
        channels.append(y.real)
        if m:
            channels.append(y.imag)
    return np.column_stack(channels)


def _order(f, box):
    lengths = np.linalg.norm(box, axis=1)
    xyz = (f*lengths) % lengths
    distances, indices = cKDTree(xyz, boxsize=lengths).query(xyz, k=13)
    if distances[:, 1].min() < 1e-7 or 2*distances[:, -1].max() >= lengths.min():
        raise ValueError('overlap or box too small for 12 unique neighbors')
    ids = indices[:, 1:]
    df = f[ids] - f[:, None, :]
    vec = _q6(((df - np.rint(df)) @ box) / distances[:, 1:, None])
    norm = np.linalg.norm(vec, axis=1)
    unit = vec / np.maximum(norm[:, None], 1e-12)
    links = np.einsum('ij,ikj->ik', unit, unit[ids]) > 0.7
    solid = links.sum(axis=1) >= 7
    largest = 0
    if solid.any():
        i, j = np.where(links & solid[:, None] & solid[ids])
        graph = csr_matrix((np.ones(len(i)), (i, ids[i, j])), shape=(len(f), len(f)))
        _, labels = connected_components(graph, directed=False)
        largest = int(np.bincount(labels[solid]).max())
    return float(norm.mean()), int(solid.sum()), largest


def _spatial(f, cells, species, mass, flags):
    # Minimum-image increments remove periodic wrapping. The mean cell removes
    # affine barostat motion. An aliased jump cannot be recovered from endpoints.
    step = np.diff(f, axis=0)
    step -= np.rint(step)
    jump = float(np.abs(step).max())
    if jump >= 0.45:
        flags.append('msd:check_unwrapping')
    unwrapped = np.concatenate([f[:1], f[:1] + np.cumsum(step, axis=0)])
    msd = {}
    for lag in (10, 50, 100):
        if len(f) <= lag:
            continue
        dr = (unwrapped[lag:] - unwrapped[:-lag]) @ cells.mean(axis=0)
        dr -= np.average(dr, axis=1, weights=mass)[:, None, :]
        sq = np.sum(dr*dr, axis=2)
        msd[f'{lag//10}ps'] = dict(origins=len(sq), all_A2=float(sq.mean()),
                                  **{s+'_A2': float(sq[:, mask].mean()) for s, mask in species.items()})
    if len(msd) < 3:
        flags.append('msd:short')
    else:
        # A rare solute can be represented by a single atom. Preserve its MSD
        # but do not infer bulk arrest from its individual short-time motion.
        for key in ['all'] + [s for s, mask in species.items() if mask.sum() >= 20]:
            a, b, c = (msd[t][key+'_A2'] for t in ('1ps', '5ps', '10ps'))
            if not (a < b < c and c > 1.0):
                flags.append('msd:low_or_nonmonotone:' + key)

    # Sample every ps including both endpoints when a production start frame exists.
    idx = np.unique(np.r_[0, np.arange(len(f)-1, -1, -10)])
    order = np.array([_order(f[i], cells[i]) for i in idx])
    max_ordered, max_cluster = (int(v) for v in order[:, 1:].max(axis=0))
    if max_cluster >= 8 or max_ordered >= 40:
        flags.append('q6:coherent_order')
    modes = {}
    if len(species) > 1:
        phase = np.exp(2j*np.pi*f[idx])
        base = (len(mass)**2 - abs(phase.sum(axis=1))**2)/(len(mass)-1)
        if np.any(base < 1e-10):
            raise ValueError('degenerate axial mode')
        for name, mask in species.items():
            x = mask.mean()
            power = abs(np.einsum('n,tnj->tj', mask-x, phase))**2 / (x*(1-x)*base)
            for axis, series in zip('abc', power.T):
                key = name + '_' + axis
                result = dict(mean=float(series.mean()), first10=float(series[idx <= 100].mean()),
                              last10=float(series[idx >= len(f)-101].mean()))
                modes[key] = result
                # Unit expectation under random fixed-count labeling. Inspect
                # sustained tenfold enhancement, not an isolated high frame.
                if max(result.values()) >= 10:
                    flags.append('composition:long_wave:' + key)
    return dict(msd=msd, max_fractional_jump=jump, order_frames=len(idx),
                mean_q6=float(order[:, 0].mean()), max_ordered_atoms=max_ordered,
                max_cluster=max_cluster, composition_power=modes)


def assess(frac, cell, numbers, thermo, target):
    """Return one run's JSON-safe review. Invalid inputs raise ValueError.

    A flagged run is retained for review. sem_h_valid=False means sem_h is
    merely the raw sample scatter, not an uncertainty for averaging replicas.
    """
    # Masses used in the chapter, with ASE as the source for other approved elements.
    elements = {13: ('Al', 26.9815385), 28: ('Ni', 58.6934), 29: ('Cu', 63.546), 40: ('Zr', 91.224)}
    z = np.asarray(numbers)
    f, cells = np.asarray(frac, dtype=float), np.asarray(cell, dtype=float)
    target = float(target)
    t, p, v, h = (np.asarray(thermo[key], dtype=float)
                  for key in ('T_K', 'P_bar', 'V_A3_atom', 'H_eV_atom'))
    if (z.shape != (800,) or not np.issubdtype(z.dtype, np.integer) or z.min() < 1 or z.max() > 118
            or t.ndim != 1 or t.size < 10 or t.size % 10 or any(x.shape != t.shape for x in (p, v, h))
            or f.ndim != 3 or f.shape[1:] != (800, 3) or cells.shape != (len(f), 3, 3)
            or len(f) not in (len(t)//10, len(t)//10 + 1)
            or not all(np.isfinite(x).all() for x in (t, p, v, h, f, cells, target))
            or min(t.min(), v.min(), target) <= 0):
        raise ValueError('invalid production grid, atomic numbers or measurements')
    volumes = np.linalg.det(cells) / len(z)
    gram = cells @ cells.transpose(0, 2, 1)
    if np.any(volumes <= 0) or not np.allclose(gram, gram*np.eye(3), atol=1e-7):
        raise ValueError('positive orthogonal MTK cell required')
    if not set(z) <= elements.keys():
        from ase.data import atomic_masses, chemical_symbols
        elements.update({int(i): (chemical_symbols[i], atomic_masses[i]) for i in np.unique(z)})
    mass = np.array([elements[i][1] for i in z])
    species = {elements[i][0]: z == i for i in np.unique(z)}
    counts = {s: int(mask.sum()) for s, mask in species.items()}
    flags = []
    if len(t) < 3000:
        flags.append('production:short')
    if not np.allclose(volumes[-(len(t)//10):], v[9::10], rtol=2e-5, atol=1e-6):
        flags.append('volume:cell_mismatch')
    stats = {}
    for name, samples, expected in [('h', h, None), ('density_g_cm3', mass.mean()*1.6605390666/v, None),
                                    ('temperature_K', t, target), ('pressure_bar', p, 1.01325)]:
        stats[name], issues = _blocks(samples, expected)
        flags.extend(name + ':' + issue for issue in issues)
    stats['volume_A3_atom'], _ = _blocks(v)
    sem = max(stats['h']['sem'] or 0., stats['h']['sem_2block'] or 0.)
    spatial = _spatial(f % 1.0, cells, species, mass, flags)
    return dict(ok=not flags, flags=flags, counts=counts, frames=len(f), samples=len(t),
                production_ps=len(t)/100, target_K=target, mean_h=stats['h']['mean'],
                sem_h=sem or float(h.std(ddof=1)), sem_h_valid=sem > 0,
                thermo=stats, **spatial)
