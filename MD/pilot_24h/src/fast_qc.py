"""Pilot resolution of relative velocity. This does not measure transition paths."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from scipy.signal import find_peaks, peak_widths
from scipy.spatial import cKDTree


SEED = 25122026
SYMBOL = {40: "Zr", 28: "Ni", 29: "Cu", 13: "Al"}
STRIDES = (1, 2, 5, 10, 20)
_METHOD = """# Временное разрешение движения центра относительно соседей

## Выборка

Использован только первый участок записи до 1000 фс включительно при шаге 1 фс.
Если дано ровно 1000 кадров, размах равен 999 фс. Разрыв сетки, нечисловая координата
либо скачок атома свыше 1 Å прерывают проверку. Запись должна сохранять порядок ID
и развёрнутые координаты. Для каждого сорта PCG64 с затравкой [25122026, Z] выбирает
без возвращения до 64 центров. В fast_shells.csv указаны индексы строк от нуля.
Двенадцать ближайших соседей и их образы определены в начальном кадре и затем
зафиксированы. Это единый кинематический контроль для всех сортов. Центры входят в
оценку независимо от будущей геометрии, смены соседей и наличия событий.

Сигнал — скорость центра минус арифметическое среднее скоростей выбранных соседей.
Общее поступательное движение вычитается автоматически. В fast_retention.csv
с интервалом 10 фс указаны средний индекс Жаккара между начальным и текущим
наборами 12 соседей, доля центров с J ≥ 0,8 и доля, не опускавшаяся ниже этого
порога на проверенных кадрах. Между ними обмен мог остаться незамеченным.

## Частота и период

Скорости рассчитаны центральной разностью по координатам с шагом текущей сетки.
После вычитания временного среднего каждой компоненты суммируются односторонние
спектры мощности по трём осям и центрам одного сорта (окно Ханна). В fast_spectrum.csv
записаны доли общей мощности. Шаг частот 1 ТГц получен дополнением нулями до 1000/δt
точек, фактическое разрешение ограничено длиной записи и окном. В fast_acf.csv
приведена АКФ без окна с делением на число пар каждого лага и нормировкой при t = 0.
Если сигнал слабее численного порога 10⁻⁷ Å/фс, АКФ не определяется.

Поиск кандидатов ограничен локальными максимумами от 3 ТГц с выраженностью от 10%
максимальной мощности этой полосы. В диапазон периодов включены все пики высотой
от 60% главного. Границы взяты по половине выраженности с минимальной шириной
один частотный интервал. Это диапазон разрешения пиков, а не доверительный интервал.

Предварительный период τ_v указывается только при единственном пике выше 3 ТГц,
отношении длинной границы периода к короткой ≤ 1,8, мощности каждого из нижних
трёх отсчётов менее 75% вершины и не менее 10 отсчётов за период при шаге 1 фс.
Первый отрицательный минимум АКФ и следующий положительный максимум должны иметь
модуль от 0,10 и выраженность от 0,08. Момент минимума сравнивается с половиной
периода с допуском 25%, положительного максимума — с полным периодом с допуском 20%.
Доминирующие частоты двух половин записи должны отличаться от общей не более чем
на max(1,5 ТГц, 20%). К концу первого периода не менее половины центров должны
сохранить J ≥ 0,8 на всех проверенных кадрах. Пороги пилотные. Итоговый период
окна равен медиане по сортам только при оценке для каждого сорта и отношении
максимума к минимуму ≤ 1,2. Для остальных случаев сохранены причины и диапазоны.

## Прореживание

В fast_phases.csv приведены все фазы шага 1, 2, 5, 10 и 20 фс без сглаживания
до прореживания. После прореживания заново рассчитываются скорости и спектры.
Ошибка velocity_nrmse получена при сравнении с плотной записью в те же центральные
моменты и нормирована на среднеквадратичную флуктуацию исходной скорости.
spectrum_tv — половина суммы абсолютных разностей нормированных спектров на общей
сетке 1 ТГц, за границей Найквиста прореженного сигнала его мощность принята нулевой.
acf_rmse — среднеквадратичное расхождение АКФ на общих лагах до 400 фс.
Диапазоны по фазам приведены в fast_qc.json. Там же сохранены доли мощности
исходного сигнала выше частоты Найквиста и выше границы 10 отсчётов на период.
Флаг ten_samples_across_band учитывает короткую границу диапазона периодов.

Это предварительная проверка одного кинематического сигнала. Для найденных
медленных координат период требует отдельной оценки. Переходы, длительности путей
и возвраты здесь не измерялись. event_convergence=false означает отсутствие
подтверждения. Поле recommended_stride_fs остаётся пустым, плотную запись сохраняют.
"""


def _write(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(rows)


def _neighbors(frame, centers, length):
    p = frame.astype(float) % length
    p[p >= length] = 0
    r, idx = cKDTree(p, boxsize=length).query(p[centers], k=13)
    if np.any(r[:,1] < 1.e-6) or not np.array_equal(idx[:,0], centers):
        raise ValueError("Duplicate periodic sites prevent defining center IDs")
    return idx[:,1:]


def _relative(x, centers, shell, length):
    # Fix the periodic image at the anchor only. Do not rewrap individual bonds
    # or swap neighbours during differentiation.
    correction = length*np.rint((x[0,shell].astype(float)-x[0,centers,None,:])/length)
    rel = x[:,centers].astype(float)
    for j in range(shell.shape[1]):
        rel -= (x[:,shell[:,j]] - correction[:,j])/shell.shape[1]
    return rel


def _velocity(offset, stride, phase):
    thin = offset[phase::stride]
    return (thin[2:] - thin[:-2])/(2*stride)


def _spectrum(v, stride):
    # All phases have exactly the same 1 THz bins. Zero completion compensates
    # only for the missing endpoints. The true resolution is no better than 1/T.
    nfft = 1000//stride
    a = v.reshape(len(v), -1)
    centered = a - a.mean(0)
    win = np.hanning(len(a))
    pw = np.abs(rfft(centered*win[:,None], n=nfft, axis=0, workers=1))**2
    s = pw.sum(axis=1)
    s[1:-1] *= 2
    power = float(np.mean(np.sum((v-v.mean(0))**2, axis=-1)))
    if power <= 1.e-14:
        return np.zeros_like(s), np.zeros(len(v)//2+1), 0.
    # Zero-padding prevents circular correlation. Normalize by actual pair count.
    nf = next_fast_len(2*len(v)-1)
    pre = rfft(centered, n=nf, axis=0, workers=1)
    ac = irfft((abs(pre)**2).sum(axis=1), n=nf, workers=1)[:len(v)//2+1]
    ac /= len(v) - np.arange(len(ac))
    return s/s.sum(), ac/ac[0], float(np.sqrt(power))


def _peaks(s):
    """Resolve oscillations away from the first two Fourier bins only."""
    if not np.any(s):
        return None, [], None
    peaks, _ = find_peaks(s, prominence=.10*s[3:].max())
    fast = peaks[(peaks >= 3) & (peaks < len(s)-1)]
    if not len(fast):
        return None, [], None
    best = int(fast[np.argmax(s[fast])])
    active = fast[s[fast] >= .60*s[best]]
    _, _, lower, upper = peak_widths(s, active, rel_height=.5)
    lo = min(float(lower.min()), int(active.min())-.5)
    hi = max(float(upper.max()), int(active.max())+.5)
    bounds = [float(1000/hi), float(1000/lo)] if lo > 0 else None
    return best, active.tolist(), bounds


def _acf_period(ac, stride):
    # An isolated negative trough is not enough to infer a period.
    dips = find_peaks(-ac, height=.10, prominence=.08)[0]
    crests = find_peaks(ac, height=.10, prominence=.08)[0]
    if len(dips):
        crests = crests[crests > dips[0]]
        if len(crests):
            return int(crests[0]*stride), int(dips[0]*stride)
    return None, int(dips[0]*stride) if len(dips) else None


def _half_peak(v):
    # Two approximately 500 fs records, no padding. Report their own bins.
    centered = v - v.mean(0)
    s = np.abs(rfft(centered*np.hanning(len(v))[:,None,None], axis=0, workers=1))**2
    s = s.sum(axis=(1,2))
    return 1000*float(1 + np.argmax(s[1:]))/len(v)


def _judge(v, s, ac, retention):
    peak, active, bounds = _peaks(s)
    period, dip = _acf_period(ac, 1)
    half = len(v)//2
    estimates = [_half_peak(v[:half]), _half_peak(v[-half:])] if peak else []
    reasons = []
    if not peak:
        reasons.append("no_fast_peak")
    else:
        expected = 1000/peak
        if len(active) > 1:
            reasons.append("multiple_peaks")
        if not bounds or bounds[1]/bounds[0] > 1.8:
            reasons.append("broad_peak")
        if peak <= 3 or s[:3].max() >= .75*s[peak]:
            reasons.append("low_frequency_overlap")
        if peak >= 100:
            reasons.append("underresolved_at_1fs")
        if period is None or abs(period/expected-1) > .20 or abs(2*dip/expected-1) > .25:
            reasons.append("acf_not_confirmed")
        if any(abs(f-peak) > max(1.5, .20*peak) for f in estimates):
            reasons.append("half_windows_disagree")
        if retention[min(int(np.ceil(expected/10)), len(retention)-1)] < .5:
            reasons.append("early_neighbor_loss")
    return dict(tau_v_fs=None if reasons else float(1000/peak),
                spectral_peak_THz=peak, spectral_period_fs=float(1000/peak) if peak else None,
                comparable_peaks_THz=active, period_range_fs=bounds, acf_period_fs=period,
                acf_first_min_fs=dip, half_peak_THz=estimates,
                reason=reasons or ["oscillation_proxy_only"])


def _phase_stats(rel, base, s1, ac1, d, phase):
    velocity = _velocity(rel, d, phase)
    s, ac, rms = _spectrum(velocity, d)
    peak, _, _ = _peaks(s)
    period, dip = _acf_period(ac, d)
    # Match central times. The coarse finite difference spans ±d fs, while
    # the reference at those same times spans ±1 fs.
    ref = base[phase+d-1::d][:len(velocity)]
    assert ref.shape == velocity.shape
    err = np.mean(np.sum((velocity-ref)**2, axis=2))
    ref2 = np.mean(np.sum((ref-ref.mean(0))**2, axis=2))
    error = float(np.sqrt(err/ref2)) if ref2 > 1.e-14 else None
    meaningful = rms > 0 and np.any(s1)
    acf_n = min(400//d+1, len(ac), len(ac1[::d]))
    ac_rmse = float(np.sqrt(np.mean((ac[:acf_n]-ac1[::d][:acf_n])**2))) if meaningful else None
    tv = .5*(abs(s - s1[:len(s)]).sum() + s1[len(s):].sum()) if meaningful else None
    values = dict(stride_fs=d, phase_fs=phase, velocity_count=len(velocity), rms_A_fs=rms,
                  velocity_nrmse=error, spectrum_tv=float(tv) if tv is not None else None,
                  acf_rmse=ac_rmse, peak_THz=peak, acf_period_fs=period, acf_first_min_fs=dip)
    return values


def _aggregate(records, d, s, diag):
    def span(key):
        values = [r[key] for r in records if r[key] is not None]
        return [min(values),max(values)] if values else None
    bounds = diag["period_range_fs"]
    fraction = lambda cutoff: float(s[np.arange(len(s)) > cutoff].sum()) if s.any() else None
    return dict(phases=len(records), peak_THz=span("peak_THz"),
                phases_with_peak=sum(r["peak_THz"] is not None for r in records),
                acf_period_fs=span("acf_period_fs"),
                phases_with_acf=sum(r["acf_period_fs"] is not None for r in records),
                velocity_nrmse=span("velocity_nrmse"), acf_rmse=span("acf_rmse"),
                spectrum_tv=span("spectrum_tv"), above_nyquist_fraction=fraction(500/d),
                fewer_than_ten_samples_fraction=fraction(100/d),
                samples_per_period_range=[x/d for x in bounds] if bounds else None,
                ten_samples_across_band=bool(bounds[0] >= 10*d) if diag["tau_v_fs"] else None)


def _save(out, result):
    (out/"fast_qc.json").write_text(json.dumps(result, indent=2, ensure_ascii=False,
                                               allow_nan=False), encoding="utf-8")
    (out/"fast_qc.md").write_text(_METHOD, encoding="utf-8")
    return result


def analyze(xyz, time_fs, z, L, masses, outdir):
    """Analyze the first 1 ps of dense, ID-aligned unwrapped NVT positions."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    x = np.asarray(xyz)
    t = np.asarray(time_fs, dtype=float)
    z = np.asarray(z)
    m = np.asarray(masses)
    L = float(L)
    if (x.ndim != 3 or x.shape[2] != 3 or len(z) < 13 or z.shape != (x.shape[1],)
            or m.shape != z.shape or t.shape != (len(x),) or not np.isfinite(L)
            or L <= 0 or not np.isin(z,list(SYMBOL)).all()):
        raise ValueError("Invalid positions, labels or cubic cell")
    result = dict(status="insufficient", event_convergence=False, event_test="not_assessed",
                  recommended_stride_fs=None, tau_v_fs=None, seed=SEED, shell_size=12, species={})
    if len(t) < 1000:
        return _save(out, dict(result, reason="shorter_than_1000_frames"))
    x, t = x[:1001], t[:1001]
    if (not np.isfinite(t).all() or not np.isfinite(x).all()
            or np.max(abs(np.diff(t) - 1)) > .005):
        return _save(out, dict(result, reason="gap_or_nonfinite_first_ps"))
    for j in range(0,len(t)-1,100):
        dx = np.diff(x[j:j+101], axis=0)
        if np.max((dx*dx).sum(2)) > 1:
            return _save(out, dict(result, reason="id_or_unwrap_jump_first_ps"))
    result.update(t_start_fs=float(t[0]), t_end_fs=float(t[-1]), n_dense_frames=len(t))
    groups = {}
    for num, name in SYMBOL.items():
        ids = np.flatnonzero(z == num)
        if len(ids):
            # Independent RNG streams keep a given element's draw reproducible.
            rng = np.random.Generator(np.random.PCG64([SEED, num]))
            groups[name] = np.sort(rng.choice(ids, min(64,len(ids)), replace=False))
    centers = np.concatenate(list(groups.values()))
    fixed = _neighbors(x[0], centers, L)
    rel = _relative(x, centers, fixed, L)
    checkpoints = np.arange(0,len(t),10)
    overlap = []
    for idx in checkpoints:
        current = _neighbors(x[idx], centers, L)
        shared = (fixed[:,:,None] == current[:,None,:]).any(-1).sum(-1)
        overlap.append(shared/(24-shared))
    overlap = np.asarray(overlap)
    methods, spectra, acfs, shells, histories = [], [], [], [], []
    start = 0
    for name, chosen in groups.items():
        span = slice(start, start+len(chosen))
        start += len(chosen)
        h = overlap[:,span]
        survived = np.logical_and.accumulate(h >= .8, axis=0).mean(1)
        histories.extend((name,t[k],h[i].mean(),(h[i]>=.8).mean(),survived[i])
                         for i,k in enumerate(checkpoints))
        shells.extend((name, int(i), *neighbors) for i, neighbors in zip(chosen, fixed[span]))
        r = rel[:,span]
        v = _velocity(r, 1, 0)
        s, ac, rms = _spectrum(v, 1)
        spectra.extend((name, f, val) for f,val in enumerate(s))
        acfs.extend((name, lag, val if rms else None) for lag,val in enumerate(ac))
        item = _judge(v, s, ac, survived)
        item.update(centers=len(chosen), velocity_rms_A_fs=rms,
                    retained_fraction_end=float(survived[-1]), by_stride_fs={})
        for d in STRIDES:
            records = [_phase_stats(r, v, s, ac, d, phase) for phase in range(d)]
            methods.extend(dict(element=name, **record) for record in records)
            item["by_stride_fs"][str(d)] = _aggregate(records,d,s,item)
        result["species"][name] = item
    _write(out/"fast_shells.csv", ["element","center_row", *[f"neighbor_{k+1}_row" for k in range(12)]], shells)
    _write(out/"fast_retention.csv", ["element","time_fs","mean_jaccard","above_0.8","survived_0.8"], histories)
    _write(out/"fast_spectrum.csv", ["element","frequency_THz","relative_power"], spectra)
    _write(out/"fast_acf.csv", ["element","lag_fs","velocity_acf"], acfs)
    _write(out/"fast_phases.csv", methods[0].keys(), [r.values() for r in methods])
    taus = [e["tau_v_fs"] for e in result["species"].values()]
    if all(v is not None for v in taus) and max(taus)/min(taus) <= 1.2:
        result.update(tau_v_fs=float(np.median(taus)), status="pilot_proxy")
    else:
        result["status"] = "unresolved"
    return _save(out,result)
