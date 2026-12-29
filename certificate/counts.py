"""Directed conditional density bounds on both parities.
Indices are nonnegative integers throughout. M=84, N=201.
"""

from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod

import numpy as np

from .outward import I, dn, exp_pos, fl, interval, need, pwr_up, sum_hi, up

M = 84
N = 201
J = 8192
G = 2**22


def spectral():
    # normalized positive half integral t/pi in [0,1], pi>3.14159.
    P = Q('3.14159')
    a = Q(1, N)
    k = np.arange(5., M + 1.)[:, None]
    n = 2048
    w = (np.arange(1., n) / n)**2

    # All squares in w are exact small dyadics.
    c = (1 - I(a) * k) * (1 + I(a))
    y = (
        I('1.09') * I(a)**2 * I(k)**3 * I(w)**2
        * (1 / (6 * (1 - I(w))**2) + (I(k) + 1) * (2 * I(k) + 1) / (6 * I(k)**2 * (1 - I(w))))
    )
    cap = np.hstack((np.minimum(1., y.h), np.ones((len(k), 1))))
    t = I(np.arange(0., n) / n) * I(P)
    b = I(k) * c * t**2 / 6
    decay = up(1. / exp_pos(interval(np.maximum(0., b.l), b.h), 8).l)
    f = sum_hi(up(decay * cap)) / n
    der = [Q(1), Q(0)]
    err = [0.] * 5
    for i in range(2, M + 1):
        der.append((i - 1) * a * (der[-1] + der[-2]))
        if i < 5:
            continue

        # sigma half tail, rational lower bound on c
        cc = (1 - i * a) * (1 + a)
        d = Q(isqrt((cc.numerator << 120) // cc.denominator), 1 << 60)
        sig = (1 / d - 1)**(i + 1) + 1 / (P**i * d * (i - 1))
        den = prod(1 - j * a for j in range(1, i))
        high = sum(
            comb(i, j) * der[j] * (Q('.06') if i - j >= 2 else Q('.5'))
            * Q('.23')**max(0, i - j - 2)
            for j in range(i + 1)
        )
        high = (high + factorial(i - 1) * a**(i - 2) / 2) / den
        e = 2 * (Q.from_float(float(f[i - 5])) + sig + high)
        err.append(fl(e)[1])
    need(max(err) < .006, 'frequency integral')
    return err


def spline():
    # Enclose recursively using nonnegative coefficients.
    lo = hi = np.ones(J + 1)
    tab = {}
    for k in range(2, M + 1):
        i = np.arange(len(lo), dtype=float)
        arr = []
        for h, rnd in ((lo, dn), (hi, up)):
            t = np.maximum(0., rnd(rnd(h * i) / ((k - 1) * J)))
            v = np.zeros(k * J + 1)
            v[:-J] = t
            v[J:] = np.maximum(0., rnd(v[J:] + t[::-1]))
            if k == 2:
                v[J] = 1.
            arr.append(v)
        lo, hi = arr
        tab[k] = (lo[: k * J // 2 + 1].copy(), hi[: k * J // 2 + 1].copy())
    return tab


def densities(tab, err, a, b, D, stop=52):
    # Return integer arrays scaled by G. Each integer fits a binary64 mantissa.
    gl = np.zeros((M + 1, stop * D))
    gu = gl.copy()
    gl[1, :D] = G
    gu[1, :D] = G
    den = 1.
    for k in range(2, M + 1):
        den = dn(den * dn((k - 1) * dn(1. - up((k - 1) * b))))
        j = np.arange(min(k, stop) * D, dtype=np.int64)
        h = np.minimum(j, k * D - j - 1).astype(float)
        l = np.maximum(0., dn(dn(h / D) - b * .5))
        r = np.minimum(k * .5, up(up((h + 1.) / D) + b * .5))
        if k == 2:
            L = ((I(l) - b) / (1 - I(b))).l
            U = (I(r) / (1 - I(b))).h
        elif k <= 4:
            dl = prod(1 - i * I(b) for i in range(1, k))
            dh = prod(1 - i * I(a) for i in range(1, k))

            def pair(x):
                if k == 3:
                    return I(np.minimum(1., x) / 2)
                p = I(x)**2 / 4
                q = I(.5) - (2 - I(x))**2 / 4
                return interval(np.where(x <= 1, p.l, q.l), np.where(x <= 1, p.h, q.h))

            m = comb(k, 2)
            L = (
                (
                    I(tab[k][0][np.floor(l * J).astype(int)])
                    - m * I(b) * pair(r)
                    - (1 + 3 * m) * I(b)**2
                )
                / dh
            ).l
            U = (
                (
                    I(tab[k][1][np.ceil(r * J).astype(int)])
                    - m * I(a) * pair(l)
                    + (1 + 3 * m + 2 * comb(m, 2)) * I(b)**2
                )
                / dl
            ).h
        else:
            cLo = ((1 - k * I(b)) * (1 + I(b))).root().l
            cHi = ((1 - k * I(a)) * (1 + I(a))).root().h
            u = np.maximum(0., dn(k * .5 - up(up(k * .5 - l) / cLo)))
            v = np.minimum(k * .5, np.maximum(0., up(k * .5 - dn(dn(k * .5 - r) / cHi))))
            L = dn(dn(tab[k][0][np.floor(u * J).astype(int)] / cHi) - err[k])
            U = up(up(tab[k][1][np.ceil(v * J).astype(int)] / cLo) + err[k])
        if k >= 3:
            U = np.minimum(U, up(pwr_up(r, k - 1) / den))
        gl[k, :len(j)] = np.floor(np.maximum(0., L) * G)
        gu[k, :len(j)] = np.ceil(U * G)
    need((gl <= gu) & (gu <= G * 1.4), 'density bounds')
    return gl, gu
