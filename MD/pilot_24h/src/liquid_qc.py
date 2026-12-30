"""Independent CPU diagnostics for a cubic, fixed-volume NVT observation.

Rows must have already been aligned by persistent atom ID. Coordinates are
unwrapped Å, times are fs. Only the reduced profiles are written to disk.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
from contextlib import nullcontext

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
try:
    from scipy.special import sph_harm_y
except ImportError:  # SciPy <1.15
    from scipy.special import sph_harm as _legacy_harm
    def sph_harm_y(l, m, theta, phi):
        return _legacy_harm(m, l, phi, theta)

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    threadpool_limits = None

SYMBOL = {40: "Zr", 28: "Ni", 29: "Cu", 13: "Al"}
_NOTES = """# Контроль короткого окна NVT

Входные координаты предполагают постоянный порядок ID и развёртку через границы куба.
На сетке 5 фс выбрана одна фаза без интерполяции. Разрыв времени либо смещение атома
свыше 1 Å за один интервал прерывает сегмент. В breaks.csv перечислены все разрывы.
Статические профили используют до 72 равномерно выбранных кадров общей сетки.
При тревоге о кристаллизации профили всего окна служат только для диагностики.

## Структура

В rdf.csv парциальные g(r) построены по ближайшим периодическим образам. Нормировка
по объёму сферического слоя учитывает Nᵢ(Nᵢ−1) для пар одного сорта. Для каждой пары
в liquid_qc.json дан первый максимум при 1,95–3,6 Å после сглаживания с σ = 0,09 Å,
при высоте от 1,15 и выраженности от 0,2. В отсутствие такого пика взят наибольший
в пределах интервала и снят признак resolved.
Граница соседства — первый минимум с выраженностью 0,06 между r₁+0,32 Å и
min(4,85 Å, 1,55r₁). Если он не найден, взят минимум внутри интервала и снят признак
resolved. В cn.csv приведены частоты координационных чисел по сорту центра и соседа.

В sq.csv приведено S(q) = ⟨|Σ exp(iq·r)|²/N⟩ без весов рассеяния. Усреднение идёт по
кадрам и всем векторам q = 2π(h,k,l)/L одинаковой длины при 0 < q ≤ 6,5 Å⁻¹.
Положение основного первого пика выбрано в интервале 1,9–3,55 Å⁻¹ по максимуму
сглаженного профиля с σ = 0,08 Å⁻¹ и весом по числу направлений. Для F_s выбрана
ближайшая сфера в пределах σ с S не ниже 85% сглаженного максимума. Пик на границе
или ниже 1,15 считается ненадёжным. В fs_vectors.csv дан один представитель каждой пары ±q.

## Динамика

В dynamics.csv общее движение центра масс вычтено с учётом масс. Для каждого сорта
приведены MSD в Å² и F_s как среднее cos(q·Δr) по атомам, выбранной сфере q
и не более чем 48 равномерно разнесённым допустимым началам отсчёта каждого лага.
Пары через разрыв исключены. Максимальный лаг равен половине самого длинного
сегмента с ограничением 10 пс. Отсчёты коррелированы. Цифры не дают числа
независимых реализаций. Для τ_α выбран первый отсчёт F_s ≤ 1/e при сохранении
условия не менее 100 фс. Метка observed_pilot обозначает предварительную оценку.
При right_censored сообщается нижняя граница, при unconfirmed — последний лаг
перед первым неподтверждённым спадом. Для неопределённого q оценка отсутствует.
tau_slowest_ps заполнено только при подтверждённом пересечении у всех сортов.

## Диагностика порядка

В order.csv записаны структурные доли и размер наибольшего связного кластера.
Для каждого атома вектор q₆ составлен из средних сферических гармоник степени 6
по соседям внутри парциальных границ. Связь согласована при действительной части
скалярного произведения нормированных векторов выше 0,7. Узлы с минимум семью
такими связями образуют граф по согласованным рёбрам. Отмечаются кластеры
от max(12, 0,03N) атомов и направленный максимум S(q) от max(30, 0,05N)
на трёх последовательных кадрах одного сегмента. Время тревоги — первый из трёх
кадров. Отдельно отмечен строго монотонный рост максимального размера. Идентичность
кластера при этом не предполагается. Период между проверками указан в order.csv.

Близость к шаблонам ГЦК, ГПУ, ОЦК и икосаэдру измерена по отсортированным косинусам
парных углов и отсортированным радиусам, делённым на их среднее. Для ОЦК берутся
14 ближайших атомов, для остальных 12. Выбран ближайший шаблон, если корень суммы
средних квадратов двух ошибок ≤ 0,10. Шаблонные доли и сигналы q₆ предварительны.
Для вывода о фазе требуются проверка на контрольных образцах и анализ развития
кластера. Ни один флаг автоматически не подтверждает фазовый переход.

В order_blocks.csv для непрерывного ряда от 18 статических кадров приводятся
девять смежных блоков, ошибки средних первой и последней третей (по три блока),
разница более двух объединённых ошибок и серии из четырёх монотонных блоков.
Корреляции и множественные сравнения могут давать ложные тревоги. Допуск остаётся
insufficient до проверки термодинамики, стационарности, достаточности времени,
независимых стартов и временного разрешения. В частности, требуется не менее
100 пс наблюдения и 30 τ_α самого медленного компонента.
"""


def _csv(path, columns, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(records)


def _time_grid(x, times):
    """Keep one phase of the 5 fs clock, never join across a missing record."""
    dt = np.diff(times)
    if not np.isfinite(times).all() or (dt <= 0).any():
        raise ValueError("time_fs must be strictly increasing and finite")
    ticks = np.rint(times - times[0]).astype(np.int64)
    if np.max(abs(times - times[0] - ticks)) > 0.005 or np.any(np.diff(ticks) == 0):
        raise ValueError("Expected integer-fs timestamps on the 1/5 fs schedule")
    d = np.diff(ticks)
    dense = np.any(d == 1)
    if dense:
        # t0 may be 1 fs (initial zero-time frame excluded).
        expected = np.where(ticks[:-1] < 9999, 1, 5)
        expected[(ticks[:-1] == 9999) & (d == 1)] = 1
    else:
        expected = np.full(len(d), 5)
    gaps = d != expected
    jumps = np.zeros_like(gaps)
    for start in range(0, len(dt), 128):
        part = x[start:start + 129]
        if not np.isfinite(part).all():
            raise ValueError("Non-finite positions in the trajectory")
        # A discontinuity of >1 Å in 1–5 fs usually indicates wrong ID order
        # or wrapped coordinates. Never use the affected pair in Fs or MSD.
        delta = np.diff(part, axis=0)
        jumps[start:start + len(delta)] = (delta * delta).sum(-1).max(-1) > 1.0
    breaks = gaps | jumps
    seg = np.r_[0, np.cumsum(breaks)]
    phase = ticks[-1] % 5 if np.any(d == 5) else 0
    keep = np.flatnonzero(ticks % 5 == phase)
    if len(keep) < 3:
        raise ValueError("Need at least three observations on the common 5 fs grid")
    # Reject gaps even when both endpoints belong to the selected phase.
    groups = np.r_[0, np.cumsum((np.diff(seg[keep]) != 0) | (np.diff(ticks[keep]) != 5))]
    return keep, groups, gaps, jumps


def _bonds(pos, length, cutoff):
    wrapped = pos % length
    wrapped[wrapped >= length] = 0.0
    tree = cKDTree(wrapped, boxsize=length)
    i, j = tree.query_pairs(cutoff, output_type="ndarray").T
    v = pos[j] - pos[i]
    v -= length * np.rint(v / length)
    r = np.sqrt(np.einsum("ij,ij->i", v, v))
    if np.any(r < 1.e-5):
        raise ValueError("Coincident periodic sites")
    return i, j, r, v, tree


def _rdf(frames, species, labels, length, out):
    """Pair counting without self terms. An ideal gas gives unity also for a=a."""
    counts = np.bincount(species)
    k = len(counts)
    n = len(species)
    edges = np.linspace(0, min(8., length / 2), int(min(8., length/2) / .04) + 1)
    dr = edges[1]
    nb = len(edges) - 1
    radii = edges[:-1] + dr / 2
    vfrac = 4 * np.pi / (3 * length**3) * np.diff(edges**3)
    hist = np.zeros((k*k, nb), dtype=np.int64)
    for pos in frames:
        i, j, r, _, _ = _bonds(pos, length, edges[-1])
        a, b = species[i], species[j]
        pair = np.minimum(a, b) * k + np.maximum(a, b)
        index = pair * nb + np.minimum(nb-1, (r/dr).astype(int))
        hist += np.bincount(index, minlength=k*k*nb).reshape(k*k, nb)
    curves = [radii, hist.sum(0) * 2 / (n * (n - 1) * vfrac * len(frames))]
    headers = ["r_A", "g_all"]
    cut = np.zeros((k, k))
    details = {}
    for a, b in zip(*np.triu_indices(k)):
        multiplicity = counts[a] * (counts[b] - int(a == b)) / (2 if a == b else 1)
        g = hist[a*k+b] / (multiplicity * vfrac * len(frames))
        y = gaussian_filter1d(g, .09/dr)
        primary = np.flatnonzero((radii >= 1.95) & (radii <= 3.6))
        peaks = np.intersect1d(primary, find_peaks(y, height=1.15, prominence=.2)[0])
        peak = peaks[0] if len(peaks) else primary[y[primary].argmax()]
        lo = radii[peak] + .32
        candidate = np.flatnonzero((radii >= lo) & (radii <= min(4.85, 1.55*radii[peak])))
        if not candidate.size:
            raise ValueError("Cubic box too small for the first coordination shell")
        minima = find_peaks(-y, prominence=.06)[0]
        good = np.intersect1d(minima, candidate)
        idx = good[0] if len(good) else candidate[y[candidate].argmin()]
        cut[a, b] = cut[b, a] = radii[idx]
        key = labels[a] + "-" + labels[b]
        details[key] = dict(peak_A=float(radii[peak]), cutoff_A=float(radii[idx]),
                            resolved=bool(len(good) and len(peaks)))
        headers.append("g_" + key)
        curves.append(g)
    _csv(out / "rdf.csv", headers, zip(*curves))
    return cut, details


def _reciprocal(frames, length, out):
    """Compute direct density Fourier sums via separable integer plane waves."""
    n = frames.shape[1]
    dq = 2*np.pi/length
    qmax = 6.5
    h = int(qmax/dq)
    grid = np.arange(-h, h+1)
    # For S(-q)=S(q), include one representative of every ± pair.
    a, b, c = np.meshgrid(grid, grid, grid[h:], indexing="ij")
    m = a*a + b*b + c*c
    use = ((c > 0) | ((c == 0) & ((b > 0) | ((b == 0) & (a > 0)))))
    use &= m * dq*dq <= qmax*qmax
    indices = np.column_stack((a[use], b[use], c[use]))
    m = m[use]
    shell, loc, mult = np.unique(m, return_inverse=True, return_counts=True)
    q = np.sqrt(shell) * dq
    vals = np.empty((len(frames), len(q)))
    strongest = []
    for f, pos in enumerate(frames):
        phase = (1j*dq) * (pos % length)
        ex, ey = [np.exp(phase[:, i, None]*grid).astype(np.complex64) for i in (0, 1)]
        ez = np.exp(phase[:, 2, None]*grid[h:]).astype(np.complex64)
        xy = (ex[:, :, None]*ey[:, None, :]).reshape(n, -1)
        amp = (xy.T @ ez).reshape(use.shape)[use]
        power = (amp.real**2 + amp.imag**2) / n
        vals[f] = np.bincount(loc, weights=power) / mult
        best = np.argmax(power)
        strongest.append((float(power[best]), float(dq*np.sqrt(m[best]))))
    # Average over all directions using the shell multiplicity in the smoothing.
    kernel = np.exp(-.5 * ((q[:,None] - q[None,:])/.08)**2) * mult
    smooth = kernel @ vals.mean(0) / kernel.sum(1)
    band = np.flatnonzero((q >= 1.9) & (q <= 3.55))
    if band.size == 0:
        raise ValueError("No wavevectors available in first S(q) peak band")
    peak = band[np.argmax(smooth[band])]
    resolved = bool(peak not in (band[0], band[-1]) and smooth[peak] > 1.15)
    # The maximum of the smooth envelope can land on a forbidden reflection.
    usable = band[(abs(q[band]-q[peak]) <= .08) & (vals[:,band].mean(0) >= .85*smooth[peak])]
    if usable.size:
        peak = usable[np.argmin(abs(q[usable]-q[peak]))]
    else:
        resolved = False
    _csv(out / "sq.csv",
         ["q_Ainv", "h2+k2+l2", "n_vectors", "S_mean", "S_smooth", "S_first_third", "S_last_third"],
         zip(q, shell, 2*mult, vals.mean(0), smooth, vals[:max(1,len(vals)//3)].mean(0),
             vals[-max(1,len(vals)//3):].mean(0)))
    wave = indices[m == shell[peak]]
    _csv(out / "fs_vectors.csv", ["h", "k", "l"], wave)
    return float(q[peak]), wave*dq, resolved, np.asarray(strongest), vals[:,peak]


def _q6_sites(i, j, v, r, n):
    """Normalized dot product for even l, one pair per undirected edge."""
    theta = np.arccos(np.clip(v[:,2]/r, -1, 1))
    phi = np.arctan2(v[:,1], v[:,0])
    y = sph_harm_y(6, np.arange(7), theta[:,None], phi[:,None])
    # Negative m are conjugates up to a phase. Include their weight explicitly.
    y[:,1:] *= np.sqrt(2)
    q = np.zeros((n, 7), dtype=complex)
    np.add.at(q, i, y)
    np.add.at(q, j, y)
    norm = np.linalg.norm(q, axis=1)
    cn = np.bincount(np.r_[i, j], minlength=n)
    q6 = np.sqrt(4*np.pi/13)*norm / np.maximum(cn, 1)
    q /= np.maximum(norm[:,None], 1.e-14)
    linked = np.einsum("ij,ij->i", q[i], q[j].conj()).real > .7
    bonds = np.bincount(np.r_[i[linked], j[linked]], minlength=n)
    solid = bonds >= 7
    edge = linked & solid[i] & solid[j]
    adj = coo_matrix((np.ones(edge.sum()), (i[edge], j[edge])), shape=(n, n))
    _, ids = connected_components(adj, directed=False)
    sizes = np.bincount(ids[solid])
    largest = int(sizes.max(initial=0))
    return q6, solid, largest, ids if largest else None


def _signature(v):
    """Translation/rotation/permutation-invariant radial and bond-angle signature."""
    r = np.linalg.norm(v, axis=-1)
    unit = v/r[...,None]
    i, j = np.triu_indices(v.shape[-2], 1)
    cos = (unit @ unit.swapaxes(-1,-2))[...,i,j]
    return np.sort(cos, axis=-1), np.sort(r, axis=-1)/r.mean(-1, keepdims=True)


def _templates():
    signs = np.array(np.meshgrid(*[[-1., 1.]]*3)).reshape(3, -1).T
    def shells(ratio):
        seed = np.array([[0,s,t*ratio] for s in (-1,1) for t in (-1,1)])
        return np.concatenate([np.roll(seed, shift, axis=1) for shift in range(3)])
    side = np.array([[np.cos(a),np.sin(a),0] for a in np.arange(6)*np.pi/3])
    caps = np.array([[np.cos(a)/np.sqrt(3), np.sin(a)/np.sqrt(3), s*np.sqrt(2/3)]
                     for a in np.arange(3)*2*np.pi/3+np.pi/6 for s in (-1,1)])
    return {name: _signature(v) for name, v in {
        "fcc":shells(1), "hcp":np.vstack((side,caps)),
        "bcc":np.vstack((.5*signs, np.eye(3), -np.eye(3))),
        "ico":shells(.5*(1+np.sqrt(5)))}.items()}


def _motif(pos, tree, length, refs):
    _, ids = tree.query(tree.data, k=15)
    v = pos[ids[:,1:]] - pos[:,None,:]
    v -= length*np.rint(v/length)
    sig = {m: _signature(v[:,:m]) for m in (12,14)}
    distances = []
    for angle, rad in refs.values():
        a, r = sig[len(rad)]
        distances.append(np.sqrt(np.mean((a-angle)**2,1) + np.mean((r-rad)**2,1)))
    distances = np.array(distances)
    return np.where(distances.min(0) <= .10, distances.argmin(0), -1)


def _order(frames, times, segments, species, labels, length, cut, peaks, s_at_q, out):
    n, k = len(species), len(labels)
    refs = _templates()
    sites = [species == t for t in range(k)]
    columns = ["time_fs", "segment", "min_r_A", "q6_mean", "q6_count",
               "q6_fraction", "largest_cluster", "largest_fraction", "S_direction_max",
               "q_direction_max_Ainv", "S_peak_shell", "bragg_flag", "q6_and_crystal_fraction"]
    columns += [name+"_fraction" for name in refs]
    columns += [s+"_"+key for s in labels for key in ("cn_mean", "q6_fraction", "ico_fraction")]
    series, coordination = [], []
    for pos, t, seg, (smax, qmax), sp in zip(frames, times, segments, peaks, s_at_q):
        i, j, r, v, tree = _bonds(pos, length, cut.max())
        good = r < cut[species[i], species[j]]
        shortest = float(r.min(initial=np.inf))
        i, j, r, v = i[good], j[good], r[good], v[good]
        cn = np.bincount(np.r_[i*k+species[j], j*k+species[i]], minlength=n*k).reshape(n,k)
        coordination.append(cn)
        q6, solid, largest, _ = _q6_sites(i, j, v, r, n)
        motif = _motif(pos, tree, length, refs)
        crystal = (motif >= 0) & (motif < 3)
        row = [t, int(seg), shortest, q6.mean(), int(solid.sum()), solid.mean(), largest,
               largest / n, smax, qmax, sp, int(smax >= max(30., .05*n)), (solid & crystal).mean()]
        row.extend((motif == a).mean() for a in range(len(refs)))
        for mask in sites:
            row.extend([cn[mask].sum(1).mean(), solid[mask].mean(), (motif[mask] == 3).mean()])
        series.append(row)
    _csv(out / "order.csv", columns, series)
    coord = np.array(coordination)
    records, means = [], {}
    for s, mask in zip(labels, sites):
        means[s] = float(coord[:,mask].sum(-1).mean())
        for which, by in enumerate([*labels, "all"]):
            z = coord[:,mask]
            h = np.bincount((z[:,:,which] if by != "all" else z.sum(2)).ravel())
            records.extend((s,by,x,int(y),y/h.sum()) for x, y in enumerate(h))
    _csv(out / "cn.csv", ["center", "neighbors", "cn", "count", "probability"], records)
    return dict(zip(columns, np.asarray(series).T)), means


def _trends(series, out):
    """Descriptive block comparison only, no independence assumption for screening."""
    rows, flagged = [], []
    times = series["time_fs"]
    for name, values in series.items():
        if "fraction" not in name and "mean" not in name and name != "S_peak_shell":
            continue
        if len(times) < 18 or series["segment"][-1] != series["segment"][0]:
            continue
        blocks = np.array([x.mean() for x in np.array_split(values, 9)])
        a, b = blocks[:3], blocks[-3:]
        se0, se1 = a.std(ddof=1)/np.sqrt(3), b.std(ddof=1)/np.sqrt(3)
        delta = b.mean()-a.mean()
        # A run of four strictly ordered block means is a warning only.
        diff = np.diff(blocks)
        trend = any((d > 0).all() or (d < 0).all() for d in np.lib.stride_tricks.sliding_window_view(diff, 3))
        shift = bool(abs(delta) > 2*np.hypot(se0, se1)+1.e-12)
        if shift:
            flagged.append(name)
        rows.append([name, *blocks, a.mean(), b.mean(), se0, se1, delta, int(shift), int(trend)])
    _csv(out / "order_blocks.csv", ["metric", *["block_"+str(i) for i in range(1,10)],
         "first_third", "last_third", "se_first", "se_last", "delta", "over_two_se",
         "four_monotonic_blocks"], rows)
    return flagged


def _decay(lag_fs, fs):
    """First 1/e crossing persisting at least 100 fs on the observed lag grid."""
    below = fs <= np.exp(-1.)
    for i in np.flatnonzero(below):
        j = np.searchsorted(lag_fs, lag_fs[i] + 100)
        if j < len(fs) and below[i:j+1].all():
            return float(lag_fs[i]/1000), None, "observed_pilot"
    if not below.any():
        return None, float(lag_fs[-1]/1000), "right_censored"
    # A late or isolated crossing cannot be confirmed or treated as non-decay.
    return None, float(lag_fs[max(0, np.flatnonzero(below)[0]-1)]/1000), "unconfirmed"


def _dynamic(grid, segments, masses, species, labels, wave, resolved, out):
    # Common grid is 5 fs. Preserve unwrapped coordinates and remove the true COM,
    # not the species COM. Only eligible pairs from one segment may contribute.
    com = np.einsum("tij,i->tj", grid, masses/masses.sum(), dtype=float)
    longest = int(np.bincount(segments).max())
    last = min((longest-1)//2, 2000)
    steps = np.unique(np.r_[np.arange(0, min(100,last)+1,2), np.arange(105,min(400,last)+1,5),
                            np.arange(410,last+1,10), last]).astype(int)
    msd, fs = np.zeros((2, len(labels), len(steps)))
    masks = [species == j for j in range(len(labels))]
    output, sample_count = [], []
    for k, step in enumerate(steps):
        available = np.flatnonzero(segments[:len(grid)-step] == segments[step:])
        origins = available[np.linspace(0, len(available)-1, min(48, len(available)), dtype=int)]
        sample_count.append(len(origins))
        delta = grid[origins+step].astype(float) - grid[origins]
        delta -= (com[origins+step] - com[origins])[:,None,:]
        dist2 = np.einsum("oij,oij->oi", delta, delta)
        # Work in bounded chunks in case the selected shell is highly degenerate.
        acc = np.zeros_like(dist2)
        for start in range(0, len(wave), 32):
            phase = delta.reshape(-1,3) @ wave[start:start+32].T
            np.cos(phase, out=phase)
            acc += phase.sum(1).reshape(dist2.shape)
        acc /= len(wave)
        for j, (label, mask) in enumerate(zip(labels,masks)):
            msd[j,k] = dist2[:,mask].mean()
            fs[j,k] = acc[:,mask].mean()
            output.append([label, int(5*step), len(available), len(origins), msd[j,k], fs[j,k]])
    _csv(out / "dynamics.csv", ["element","lag_fs","eligible_origins","origins","msd_A2","Fs"], output)
    by = {}
    for j, label in enumerate(labels):
        tau, bound, status = _decay(steps*5, fs[j])
        if not resolved:
            tau, bound, status = None, None, "q_unresolved"
        elif sample_count[-1] < 10 or last == 0:
            tau, bound, status = None, None, "too_few_origins"
        by[label] = dict(tau_alpha_ps=tau, tau_lower_bound_ps=bound, tau_status=status,
                         msd_last_A2=float(msd[j,-1]), Fs_last=float(fs[j,-1]))
    return by, float(steps[-1]*.005)


def _alerts(series, n):
    cluster = series["largest_cluster"]
    high = cluster >= max(12, .03*n)
    times = series["time_fs"]
    same = series["segment"][2:] == series["segment"][:-2]
    sustained = high[2:] & high[1:-1] & high[:-2] & same
    growth = sustained & (cluster[2:] > cluster[1:-1]) & (cluster[1:-1] > cluster[:-2])
    bragg = series["bragg_flag"].astype(bool)
    narrow = bragg[2:] & bragg[1:-1] & bragg[:-2] & same
    first = lambda x: float(times[np.flatnonzero(x)[0]]) if x.any() else None
    return dict(cluster_alert_fs=first(sustained), cluster_growth_fs=first(growth),
                bragg_alert_fs=first(narrow))


def analyze(xyz, time_fs, z, L, masses, outdir):
    """Save RDF, reciprocal-space, coordination, order and relaxation profiles.

    Pilot diagnostics do not in isolation accept a stationary production window.
    No identity repair, coordinate interpolation or phase removal is performed.
    """
    x = np.asarray(xyz)
    t = np.asarray(time_fs, dtype=float)
    z = np.asarray(z)
    masses = np.asarray(masses, dtype=float)
    L = float(L)
    if (x.ndim != 3 or x.shape[2] != 3 or len(x) < 3 or t.shape != (len(x),)
            or z.shape != (x.shape[1],) or len(z) < 15 or masses.shape != z.shape
            or not np.isfinite(masses).all() or np.any(masses <= 0)
            or not np.isfinite(L) or L < 9 or L > 60 or not np.isin(z, list(SYMBOL)).all()):
        raise ValueError("Invalid cubic window, element, mass, or trajectory arrays")
    distinct = [num for num in SYMBOL if np.any(z == num)]
    labels = [SYMBOL[num] for num in distinct]
    species = np.argmax(z[:,None] == distinct, axis=1)
    if min(np.bincount(species)) < 2:
        raise ValueError("Need at least two atoms of each present species for partial RDF")
    ids, segments, gaps, jumps = _time_grid(x, t)
    grid = x[ids]
    pick = np.unique(np.linspace(0, len(ids)-1, min(72,len(ids), max(3,1+len(ids)//10))).round().astype(int))
    frames = grid[pick].astype(float)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    _csv(out / "breaks.csv", ["before_fs","after_fs","sampling_gap","jump_gt_1A"],
         ((t[i],t[i+1],int(gaps[i]),int(jumps[i])) for i in np.flatnonzero(gaps|jumps)))
    with (threadpool_limits(limits=2, user_api="blas") if threadpool_limits else nullcontext()):
        cut, detail = _rdf(frames, species, labels, L, out)
        q, wave, resolved, peaks, sq = _reciprocal(frames, L, out)
        series, means = _order(frames, t[ids[pick]], segments[pick], species, labels, L,
                               cut, peaks, sq, out)
        alerts = _alerts(series, len(z))
        shifted = _trends(series, out)
        by, lag = _dynamic(grid, segments, masses, species, labels, wave, resolved, out)
    flags = []
    if np.any(gaps): flags.append("missing_time")
    if np.any(jumps): flags.append("unwrapped_jump")
    if not resolved: flags.append("weak_or_edge_peak")
    if any(not p["resolved"] for p in detail.values()): flags.append("rdf_cutoff_fallback")
    if shifted: flags.append("order_shift_over_two_se")
    for key, value in alerts.items():
        if value is not None: flags.append(key[:-3])
    for label in labels:
        by[label]["cn_mean"] = means[label]
    taus = [d["tau_alpha_ps"] for d in by.values()]
    slow = max(taus) if all(v is not None for v in taus) else None
    if slow is None: flags.append("unresolved_tau")
    required = max(100., 30*slow) if slow is not None else None
    duration = float((t[-1]-t[0])/1000)
    if duration < (required or 100.): flags.append("short_window")
    if any(v is not None for v in alerts.values()): flags.append("review_before_pooling")
    result = dict(status="insufficient", flags=flags, duration_ps=duration,
                  gap_count=int(gaps.sum()), jump_count=int(jumps.sum()),
                  segments=int(segments[-1]+1), common_grid_fs=5, static_frames=len(pick),
                  density_g_cm3=float(masses.sum()*1.66053906660/L**3),
                  q_peak_Ainv=q, q_resolved=resolved, q_vectors=int(len(wave)*2),
                  S_peak_shell=float(sq.mean()), rdf=detail, species=by,
                  tau_slowest_ps=slow, last_lag_ps=lag, min_observation_ps=required,
                  largest_cluster_max=int(series["largest_cluster"].max()),
                  q6_fraction_mean=float(series["q6_fraction"].mean()),
                  ico_fraction_mean=float(series["ico_fraction"].mean()),
                  min_distance_A=float(series["min_r_A"].min()), **alerts,
                  structural_shifts=shifted)
    (out/"liquid_qc.json").write_text(json.dumps(result, ensure_ascii=False, indent=2,
                                                  allow_nan=False), encoding="utf-8")
    (out/"liquid_qc.md").write_text(_NOTES, encoding="utf-8")
    return result
