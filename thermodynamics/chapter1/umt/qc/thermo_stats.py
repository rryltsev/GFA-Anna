"""Statistics for the 1566 K GRACE pilot. No MD engine or trajectory dependency."""

import numpy as np


EV_TO_KJ_MOL = 96.48533212331002
BAR_A3_TO_KJ_MOL = 6.02214076e-5
AMU_A3_TO_G_CM3 = 1.66053906660


def enthalpy(potential_ev, kinetic_ev, pressure_bar, volume_a3, atoms):
    """Total energies per cell -> kJ/mol of atoms. For H_ext use external p0."""
    return ((np.asarray(potential_ev) + np.asarray(kinetic_ev)) * EV_TO_KJ_MOL
            + np.asarray(pressure_bar) * np.asarray(volume_a3) * BAR_A3_TO_KJ_MOL) / atoms


def inefficiency(samples):
    """Estimate g=2*tau_int (in samples) via initial monotone positive lag pairs.

    This is a diagnostic for the chosen window, not a convergence certificate.
    Cap at half the record and do not claim more independent samples than frames.
    """
    x = np.asarray(samples, dtype=float)
    if len(x) < 4 or np.ptp(x) == 0:
        return 1.0
    x = x - x.mean()
    nfft = 1 << (2 * len(x) - 1).bit_length()
    f = np.fft.rfft(x, nfft)
    ac = np.fft.irfft(f.real**2 + f.imag**2, nfft)[:2 * (len(x) // 4)]
    pairs = (ac / ac[0]).reshape(-1, 2).sum(axis=1)
    gamma = np.minimum.accumulate(pairs)
    return float(np.clip(2 * gamma[gamma > 0].sum() - 1, 1, len(x)))


def block_summary(samples, target=None):
    """Preserve the full mean, report block-size sensitivity and first/last drift."""
    x = np.asarray(samples, dtype=float)
    if x.ndim != 1 or not len(x) or not np.isfinite(x).all():
        raise ValueError("Need a non-empty, finite scalar series")
    g = inefficiency(x)
    # Use an even number of contiguous blocks, at least 5*g frames each.
    # Omit at most one frame per block in total for this diagnostic only.
    nblocks = 2 * int(len(x) // (2 * np.ceil(5 * g)))
    size = len(x) // nblocks if nblocks else 0
    out = {
        "mean": float(x.mean()), "g_frames": g, "n_eff": len(x) / g,
        "block_frames": size, "blocks": nblocks, "sem": None,
        "sem_2block": None, "difference_halves": None,
    }
    if np.ptp(x) == 0:
        return out, ["constant"]
    if nblocks < 8:
        return out, ["short"]
    start = (len(x) - nblocks * size) // 2
    b = x[start:start + nblocks * size].reshape(nblocks, size).mean(axis=1)
    first, last = np.split(b, 2)
    drift = float(last.mean() - first.mean())
    drift_se = np.sqrt((first.var(ddof=1) + last.var(ddof=1)) / len(first))
    sem = float(b.std(ddof=1) / np.sqrt(nblocks))
    sem2 = float(b.reshape(-1, 2).mean(axis=1).std(ddof=1) / np.sqrt(nblocks / 2))
    out.update(sem=sem, sem_2block=sem2, difference_halves=drift)
    flags = []
    if max(sem, sem2) == 0:
        flags.append("zero_block_variance")
    if abs(drift) > 3 * drift_se:
        flags.append("drift")
    if target is not None and abs(x.mean() - target) > 3 * max(sem, sem2):
        flags.append("off_target")
    return out, flags


def state_estimate(replicas):
    """Equal weight for independent starts. Never add the two SEMs in quadrature."""
    if len(replicas) != 3:
        raise ValueError("The pilot calls for three independent replicas")
    means = np.array([row["mean"] for row in replicas])
    sigma = float(means.std(ddof=1) / np.sqrt(len(means)))
    out = dict(mean=float(means.mean()), sem_starts=sigma, sem_blocks=None, sem=None)
    if all(row["sem"] is not None for row in replicas):
        within = float(np.linalg.norm([max(r["sem"], r["sem_2block"]) for r in replicas])
                       / len(means))
        out.update(sem_blocks=within, sem=max(sigma, within))
    return out


def mixing_estimates(alloys, references, fractions, error="sem"):
    """One shared set of pure references in all rows, independent alloy runs."""
    x = np.asarray(fractions, dtype=float)
    if (x.shape != (len(alloys), len(references)) or not np.isfinite(x).all()
            or (x < 0).any() or not np.allclose(x.sum(axis=1), 1.0, rtol=0, atol=1e-12)):
        raise ValueError("Bad realized fractions")
    dh = np.array([r["mean"] for r in alloys]) - x @ [r["mean"] for r in references]
    if any(r[error] is None for r in [*alloys, *references]):
        return dh, None
    a = np.array([r[error] for r in alloys])
    z = np.array([r[error] for r in references])
    cov = np.diag(a**2) + (x * z**2) @ x.T
    return dh, cov
