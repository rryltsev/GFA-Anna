def q6_vectors(unit):
    """Real spherical harmonics l=6 with sqrt(4*pi/13) normalization."""
    z = unit[..., 2]
    xy = unit[..., 0] + 1j * unit[..., 1]
    diag = np.ones_like(z)
    channels = []
    for m in range(7):
        if m:
            diag = -(2*m - 1) * xy * diag
        prev, v = 0, diag
        for ell in range(m + 1, 7):
            prev, v = v, ((2*ell - 1)*z*v - (ell + m - 1)*prev) / (ell - m)
        factor = math.sqrt((2 if m else 1) * math.factorial(6-m) / math.factorial(6+m))
        y = factor * v.mean(axis=1)
        channels.append(y.real)
        if m:
            channels.append(y.imag)
    return np.column_stack(channels)

import numpy as np, math  # q6_vectors from umt/al1565/qc/phase_check.py, lines 28-46
