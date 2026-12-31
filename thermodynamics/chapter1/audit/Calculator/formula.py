"""Numerical reconstruction of selected Miedema Calculator binary outputs.

These are calculator columns, not an assignment of a liquid phase or an
identification of which column supplied the thesis. Values are in kJ/mol
of atoms. Run this module directly to replay the recorded controls.
"""
from math import isfinite


def calc(paramsA, paramsB, x, P, Q, R, Htrans=0, *, scale=True):
    """Use element tuples (phi, n_WS, V, R/P, aV) and atomic fraction x of A.

    Pass the calculator's *pair* parameters P, Q and R. In particular, Q is
    not Q/P. The element R/P entries are retained for traceability, not
    multiplied again. Htrans, if supplied, is an already weighted molar
    contribution. Its addition after scaling is provisional for nonzero
    values. It does not modify the dilute limits or the scale factors.
    Set scale=False for unscaled compound outputs (observed for Al-Sc,
    Al-Ti and Cu-In). The setting is explicit, not inferred from R.
    """
    phiA, nA, vA, _, aA = paramsA
    phiB, nB, vB, _, aB = paramsB
    if not all(map(isfinite, (phiA, nA, vA, aA, phiB, nB, vB, aB,
                              x, P, Q, R, Htrans))):
        raise ValueError("Nonfinite calculator input")
    if not 0 <= x <= 1 or min(nA, nB, vA, vB) <= 0:
        raise ValueError("Require 0 <= x <= 1 and positive n_WS and V")
    y = 1 - x
    d = phiA - phiB
    n, m = nA ** (1/3), nB ** (1/3)
    gamma = (-P*d*d + Q*(n-m)**2 - R) / (0.5*(1/n + 1/m))
    A, B = vA ** (2/3), vB ** (2/3)
    surface = x*A + y*B
    u = x*A / surface

    # AB is A dissolved in B (x -> 0), BA is B dissolved in A (x -> 1).
    # In both dilute limits the order multiplier tends to one.
    ab = gamma*A*(1 + aA*d)
    ba = gamma*B*(1 - aB*d)

    def energy(k):
        # Apply the order multiplier twice, first in the surface correction
        # and then with the recomputed surface fractions. No further iteration.
        f0 = 1 + k*(u*(1-u))**2
        S = A*(1 + aA*d*(1-u)*f0)
        T = B*(1 - aB*d*u*f0)
        if min(S, T) <= 0:
            raise ValueError("Nonpositive corrected surface")
        total = x*S + y*T
        U = x*S / total
        f = 1 + k*(U*(1-U))**2
        return gamma*x*y*S*T/total*f, S, T

    chem = energy(0)[0]
    alonso = energy(4)[0]
    orig, S, T = energy(8)
    # ZSL uses uncorrected surfaces. ZRF uses the k=8 corrected surfaces.
    # The numerical factor 3.2598 was inferred from the displayed ratios
    # on Cu-Zr and checked on Ni-Zr, without using experimental enthalpies.
    sc_zsl = 1 - min(x, y)*abs(A - B)/surface
    sc_zrf = 3.2598*S*T/(S+T)**2
    if not scale:
        sc_zsl = sc_zrf = 1.0
    return dict(Gamma=gamma, AB=ab, BA=ba, Chem=chem + Htrans,
                Alonso=alonso + Htrans, Orig=orig + Htrans,
                ZSL=orig*sc_zsl + Htrans, ZRF=orig*sc_zrf + Htrans,
                ScZSL=sc_zsl, ScZRF=sc_zrf)


def _check():
    """Controls copied at displayed precision. No experimental data used."""
    cu = (4.45, 3.18, 7.12, 0.3, 0.07)
    ni89 = (5.2, 5.36, 6.6, 1, 0.04)
    ni07 = (5.26, 5.36, 6.6, 1, 0.04)
    zr89 = (3.45, 2.8, 14, 1, 0.04)
    zr07 = (3.68, 2.8, 14, 1, 0.04)
    al89 = (4.2, 2.7, 10, 1.9, 0.07)
    sc89 = (3.25, 2.05, 15.03, 0.7, 0.07)
    ti89 = (3.8, 3.51, 10.58, 1, 0.04)
    in07 = (3.9, 1.6, 15.75, 1.9, 0.07)
    controls = [
        (cu, zr89, .5, dict(Gamma=-19.722087, AB=-78.101010, BA=-109.978924,
                            Chem=-22.721676, Alonso=-28.121444, Orig=-33.611743,
                            ZSL=-26.161940, ZRF=-26.486656, ScZSL=.778357, ScZRF=.788018)),
        (cu, zr07, .5, dict(Gamma=-11.401462, AB=-44.471313, BA=-64.188808,
                            Chem=-13.080290, Alonso=-16.156433, Orig=-19.274350,
                            ZSL=-15.002328, ZRF=-15.135300, ScZSL=.778357, ScZRF=.785256)),
        (cu, zr89, .685, dict(Orig=-30.527783, ZSL=-25.884228, ZRF=-24.030445,
                              ScZSL=.847891, ScZRF=.787166)),
        (cu, zr07, .685, dict(Orig=-17.704432, ZSL=-15.011426, ZRF=-13.889795,
                              ScZSL=.847891, ScZRF=.784538)),
        (ni89, zr89, .9, dict(Gamma=-43.722373, AB=-164.607692, BA=-236.195723,
                              Orig=-22.743662, ZSL=-21.353732, ZRF=-17.743112,
                              ScZSL=.938887, ScZRF=.780134)),
        (ni07, zr07, .5, dict(Gamma=-31.170835, AB=-116.607379, BA=-169.621415,
                              Orig=-50.870336, ZSL=-38.379563, ZRF=-39.752837,
                              ScZSL=.754459, ScZRF=.781454)),
    ]
    cases = [(a, b, x, (14.2, 133.48, 0), True, expected)
             for a, b, x, expected in controls]
    cases.extend([
        (al89, sc89, .694, (12.35, 116.09, 16.4255), False,
         dict(Gamma=-34.330399, AB=-169.944212, BA=-195.178733,
              Orig=-55.491034, ZSL=-55.491034, ZRF=-55.491034, ScZSL=1, ScZRF=1)),
        (al89, ti89, .4, (12.35, 116.09, 23.465), False,
         dict(Gamma=-34.241606, AB=-163.385651, BA=-162.382669,
              Orig=-57.164472, ZSL=-57.164472, ZRF=-57.164472, ScZSL=1, ScZRF=1)),
        (cu, in07, .5, (12.35, 116.09, 7.0395), False,
         dict(Gamma=-0.341967, AB=-1.314351, BA=-2.065956,
              Orig=-0.584179, ZSL=-0.584179, ZRF=-0.584179, ScZSL=1, ScZRF=1)),
    ])
    errors = []
    for a, b, x, pair, scale, expected in cases:
        actual = calc(a, b, x, *pair, scale=scale)
        for k, v in expected.items():
            err = abs(actual[k] - v)
            if err > 5.00001e-7:
                raise AssertionError((a, b, x, k, actual[k], v))
            errors.append(err)
        swapped = calc(b, a, 1-x, *pair, scale=scale)
        for k, v in actual.items():
            other = {"AB": "BA", "BA": "AB"}.get(k, k)
            if abs(v - swapped[other]) > 1e-10:
                raise AssertionError(("A/B reversal", a, b, x, k))
        for end in (0, 1):
            pure = calc(a, b, end, *pair, scale=scale)
            if any(pure[k] for k in ("Chem", "Alonso", "Orig", "ZSL", "ZRF")):
                raise AssertionError(("pure limit", a, b, end))
    print(f"{len(cases)} controls, {len(errors)} values, max error {max(errors):.4g}")


if __name__ == "__main__":
    _check()
