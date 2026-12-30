"""Matched 5 ps NVE checks for section 4.1 of TLS_Zr_MD_Codex_v2.

Only NumPy is required. No MD engine is loaded. Inputs are never changed.
"""

import csv
from pathlib import Path

import numpy as np


KB = 8.617333262145e-5  # eV/K
SPECIES = {13: ("Al", 26.9815385), 28: ("Ni", 58.6934),
           29: ("Cu", 63.546), 40: ("Zr", 91.224)}
DT = (1.0, 0.5)
SPAN = 5000  # fs
DRIFT_LIMIT = 0.01  # kBT per atom in 5 ps, section 4.1
# Additional screening tolerances, not physical criteria for the liquid.
TV_LIMIT = 0.10
CENTROID_LIMIT = 0.10
T_LIMIT = 0.10
FORCE_LIMIT = 0.25
DIST_LIMIT = 0.10


def _validate(data, dt, n):
    size = int(SPAN / dt) + 1
    values = {}
    for field in ("t_fs", "e_total", "T", "fmax", "rmin", "v"):
        x = np.asarray(data.get(field))
        shape = (size, n, 3) if field == "v" else (size,)
        if x.shape != shape or x.dtype.kind not in "iuf" or not np.isfinite(x).all():
            raise ValueError(f"dt={dt}, {field}: expected finite numeric array {shape}")
        values[field] = x if field == "v" else x.astype(float, copy=False)
    if not np.allclose(values["t_fs"], np.arange(size) * dt, rtol=0, atol=1e-7):
        raise ValueError(f"dt={dt}: expected regular samples from 0 to {SPAN} fs")
    if (np.min(values["T"]) <= 0 or np.min(values["rmin"]) <= 0
            or np.min(values["fmax"]) < 0):
        raise ValueError(f"dt={dt}: invalid T, fmax or rmin")
    return values


def _summarize(data, n):
    t = data["t_fs"]
    tc = t - t.mean()
    energy = (data["e_total"] - data["e_total"][0]) / n
    drift = float((tc @ energy) / (tc @ tc) * SPAN)
    T = data["T"]
    kT = float(T.mean()) * KB
    force, dist = data["fmax"], data["rmin"]
    return dict(
        T_mean_K=float(T.mean()), T_min_K=float(T.min()), T_max_K=float(T.max()),
        drift_eV_atom_5ps=drift, drift_kBT=abs(drift) / kT,
        limit_eV_atom=DRIFT_LIMIT * kT, drift_pass=abs(drift) < DRIFT_LIMIT * kT,
        endpoint_eV_atom=float(energy[-1]),
        end_blocks_eV_atom=float(energy[t > 4500].mean() - energy[t < 500].mean()),
        range_eV_atom=float(np.ptp(energy)),
        largest_step_kBT=float(np.abs(np.diff(energy)).max()) / kT,
        fmax_eV_A=float(force.max()), fmax_time_fs=float(t[force.argmax()]),
        fmax_p99_eV_A=float(np.quantile(force, .99)),
        rmin_A=float(dist.min()), rmin_time_fs=float(t[dist.argmin()]),
        rmin_p01_A=float(np.quantile(dist, .01)),
    )


def _spectra(v, z, dt):
    """Welch spectra. Sum independent Cartesian powers, never average velocities first."""
    mass = np.array([SPECIES[int(i)][1] for i in z])
    com = np.einsum("tij,i->tj", v, mass / mass.sum())
    size = int(1000 / dt)
    win = np.hanning(size)[:, None, None]
    freq = np.fft.rfftfreq(size, d=dt / 1000)[1:]  # THz, DC omitted
    power = {}
    for number in np.unique(z):
        symbol = SPECIES[int(number)][0]
        ids = np.flatnonzero(z == number)
        p = np.zeros_like(freq)
        for start in range(0, len(v) - size + 1, size // 2):
            span = slice(start, start + size)
            x = v[span][:, ids, :] - com[span, None, :]
            x -= x.mean(axis=0)
            fft = np.fft.rfft(x * win, axis=0)[1:]
            p += np.sum(np.abs(fft) ** 2, axis=(1, 2))
        p[-1] *= .5  # one-sided spectrum, Nyquist has no negative-frequency partner
        if not np.isfinite(p.sum()) or p.sum() < 1e-20:
            raise ValueError(f"dt={dt}: no finite internal velocity spectrum for {symbol}")
        power[symbol] = p / p.sum()
    return freq, power, float(np.linalg.norm(com, axis=1).max())


def _compare_spectra(curves):
    result = {}
    f, coarse = curves[1.0]
    g, fine = curves[0.5]
    assert np.allclose(f, g[:len(f)])
    for symbol, p in coarse.items():
        q = fine[symbol]
        # Include the fine-grid tail above the coarse Nyquist frequency.
        tail = float(q[len(f):].sum())
        tv = float((abs(p - q[:len(f)]).sum() + tail) / 2)
        delta = float(abs(f @ p - g @ q))
        # Half a frequency bin is the minimum meaningful tolerance.
        limit = max(.5, CENTROID_LIMIT * float(g @ q))
        result[symbol] = dict(total_variation=tv, centroid_delta_THz=delta,
                              centroid_limit_THz=limit, fine_tail_fraction=tail,
                              passed=tv <= TV_LIMIT and delta <= limit)
    return result


def _compare_stats(coarse, fine):
    def change(key):
        return abs(coarse[key] - fine[key]) / max(abs(fine[key]), 1e-15)
    return {key: change(key) for key in ("T_mean_K", "fmax_p99_eV_A", "rmin_p01_A")}


def analyze(branches, z, outdir):
    """Compare 1 and 0.5 fs branches. Return plain JSON data and write CSV + Markdown.

    Each branch holds t_fs, e_total (whole cell, eV), T (K), fmax (eV/Å),
    rmin (Å), v (Å/fs), sampled every step including both endpoints.
    """
    z = np.asarray(z)
    if z.ndim != 1 or not len(z) or not np.isin(z, list(SPECIES)).all():
        raise ValueError("z must contain atomic numbers for Zr, Ni, Cu or Al")
    if set(branches) != set(DT):
        raise ValueError("both branches 1.0 and 0.5 fs are required")
    data = {dt: _validate(branches[dt], dt, len(z)) for dt in DT}
    a, b = data[1.0], data[0.5]
    de = abs(float(a["e_total"][0] - b["e_total"][0])) / len(z)
    dv = float(np.max(np.abs(a["v"][0].astype(float) - b["v"][0])))
    dr = abs(float(a["rmin"][0] - b["rmin"][0]))
    initial = de <= 1e-5 and dv <= 1e-7 and dr <= 1e-5
    reasons = [] if initial else ["Различаются исходные энергии, скорости или rmin."]
    summaries, curves = {}, {}
    for dt, values in data.items():
        item = _summarize(values, len(z))
        f, psd, com_max = _spectra(values["v"], z, dt)
        curves[dt] = (f, psd)
        item["vcom_max_A_fs"] = com_max
        item["spectra"] = {
            sym: dict(peak_THz=float(f[p.argmax()]), centroid_THz=float(f @ p),
                      p90_THz=float(f[np.searchsorted(p.cumsum(), .9)]))
            for sym, p in psd.items()
        }
        summaries[str(dt)] = item
        if not item["drift_pass"]:
            reasons.append(f"При шаге {dt} фс дрейф достигает или превышает 0,01 kBT.")
    spectra = _compare_spectra(curves)
    spectra_ok = all(x["passed"] for x in spectra.values())
    for sym, metrics in spectra.items():
        if not metrics["passed"]:
            reasons.append(f"Спектр {sym} чувствителен к шагу.")
    changes = _compare_stats(summaries["1.0"], summaries["0.5"])
    stable = (changes["T_mean_K"] <= T_LIMIT and changes["fmax_p99_eV_A"] <= FORCE_LIMIT
              and changes["rmin_p01_A"] <= DIST_LIMIT)
    if not stable:
        reasons.append("Температура или квантили экстремальных сил и расстояний зависят от шага.")
    for dt, item in summaries.items():
        if (item["largest_step_kBT"] > DRIFT_LIMIT or
                item["fmax_eV_A"] > 2 * item["fmax_p99_eV_A"] or
                item["rmin_A"] < .7 * item["rmin_p01_A"]):
            stable = False
            reasons.append(f"При шаге {dt} фс обнаружен скачок энергии или экстремальный контакт.")
    comparison = dict(initial_match=initial, initial_delta_eV_atom=de, initial_max_dv_A_fs=dv,
                      initial_delta_rmin_A=dr, spectra_pass=spectra_ok, spectra=spectra,
                      stability_pass=stable, relative_changes=changes)
    result = dict(passed=not reasons, status="pass" if not reasons else "review",
                  reasons=reasons, n_atoms=len(z), branches=summaries, comparison=comparison)
    out = Path(outdir)
    out.mkdir(exist_ok=True, parents=True)
    with (out / "nve_spectra.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["dt_fs", "species", "frequency_THz", "power_fraction"])
        for dt, (freq, psd) in curves.items():
            for sym, p in psd.items():
                writer.writerows((dt, sym, f, value) for f, value in zip(freq, p))
    (out / "nve_qc.md").write_text(_description(result), encoding="utf-8")
    return result


def _description(result):
    lines = [
        "# Сравнение двух ветвей NVE за 5 пс", "",
        f"Число атомов {result['n_atoms']}. Итог технической пробы **{result['status']}**.",
        " ".join(result["reasons"]) or "Обе ветви укладываются в ориентиры этой пробы.", "",
        "| Шаг, фс | ⟨T⟩, К | Тренд, мэВ/атом | Модуль тренда / kBT | ΔE концов, мэВ/атом | Fmax, эВ/Å | rmin, Å |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for dt, row in result["branches"].items():
        lines.append(f"| {dt} | {row['T_mean_K']:.2f} | {1000*row['drift_eV_atom_5ps']:.5f} | "
                     f"{row['drift_kBT']:.6g} | {1000*row['endpoint_eV_atom']:.5f} | "
                     f"{row['fmax_eV_A']:.3f} | {row['rmin_A']:.3f} |")
    lines += [
        "", "Тренд равен наклону МНК для полной энергии на атом, умноженному на 5 пс. "
        "Пункт 4.1 задаёт ориентир ниже 0,01 kBT по модулю. Использована средняя T каждой ветви. "
        "Разность последнего и первого отсчётов показана отдельно.", "",
        "| Сорт | Пики 1 / 0,5 фс, ТГц | Центроиды 1 / 0,5 фс, ТГц | Полная вариация |",
        "|---|---:|---:|---:|",
    ]
    for sym, values in result["comparison"]["spectra"].items():
        a, b = (result["branches"][str(dt)]["spectra"][sym] for dt in DT)
        lines.append(f"| {sym} | {a['peak_THz']:g} / {b['peak_THz']:g} | "
                     f"{a['centroid_THz']:.3f} / {b['centroid_THz']:.3f} | "
                     f"{values['total_variation']:.4f} |")
    lines += [
        "", "В каждом кадре вычтена скорость центра масс. Метод Уэлча использует девять окон Ханна "
        "по 1 пс с перекрытием 50% и удалением среднего каждой компоненты в окне. "
        "Мощности суммируются по компонентам и атомам одного сорта. В nve_spectra.csv "
        "приведены доли мощности в положительных частотах с шагом 1 ТГц. "
        "Спектр скорости атома не определяет период конкретной деформации оболочки.", "",
        "Дополнительные ориентиры этой технической пробы", "",
        "- Для спектров половина суммы модулей разностей долей не выше 0,10. "
        "Выше 500 ТГц спектр грубой сетки дополнен нулями. Разность центроидов не больше "
        "максимума из 0,5 ТГц и 10% центроида на мелкой сетке.",
        "- По отношению к шагу 0,5 фс изменения средней T, 99-го процентиля Fmax и "
        "1-го процентиля rmin ограничены 10%, 25% и 10%. Дополнительные поводы для проверки "
        "дают скачок энергии за шаг выше 0,01 kBT на атом, Fmax выше удвоенного 99-го процентиля "
        "или rmin ниже 70% от 1-го процентиля.",
        "- Для старта допуски по энергии на атом, компонентам скоростей и rmin равны "
        "10⁻⁵ эВ, 10⁻⁷ Å/фс и 10⁻⁵ Å. Совпадение всех координат и рестарт проверяются отдельно.",
        "", "Результат относится только к шагу интегрирования. Для допуска окна нужны отдельные "
        "проверки жидкости и временного разрешения.", "",
    ]
    return "\n".join(lines)
