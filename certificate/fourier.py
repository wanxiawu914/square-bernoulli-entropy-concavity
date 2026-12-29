"""A certified enclosure of the quadrature node values for the variance band.
Only the *outer* variable uses Gauss-Legendre. The inner integral is evaluated
algebraically using the first 217 Taylor coefficients of f''.
"""

from fractions import Fraction as Q
from math import comb, factorial

import numpy as np

from .outward import (I, dn, exp_pos, fl, interval, log_pos, need, sum_hi, sum_lo, up)

H = 5
R = 128
Z = 1024
X = 32
rr = np.arange(-5., 134.) / R
zz = np.arange(85., 204.) / Z
xx = np.arange(-325., 326.) / X
M = 216
PI = interval(
    fl(Q('3.14159265358979323846264338327950288'))[0],
    fl(Q('3.14159265358979323846264338327950289'))[1]
)
LPI = (log_pos(PI.l * 2).l, log_pos(PI.h * 2).h)
LOG2PI = interval(*LPI)


def coeff(r, z):
    # Coefficients in the probabilist's Hermite basis, excluding -x^2/2.
    r = I(r)
    z = I(z)
    B = I(3).root() * r / 8
    b2 = I(Q(3, 64)) * r**2
    return [
        -LOG2PI / 2 - 3 * b2 * z**2,
        B * (I('.45') + I('1.18125') * r**2) * z**3,
        -9 * b2 * z**2,
        B * z + B * (I('.675') + I('.928125') * r**2) * z**3,
        -(I('.0375') + I('.0984375') * r**2) * z**2,
        B * (I('.125') + I('.1078125') * r**2) * z**3
    ]


def hermite(x):
    h = [I(1.), I(x)]
    for j in range(1, 5):
        h.append(I(x) * h[-1] - j * h[-2])
    return h


def log_reference(r, z, x):
    return sum(a * b for a, b in zip(coeff(r, z), hermite(x))) - I(x)**2 / 2


def quad():
    # isolating all 16 simple roots of P_16 using integer signs
    n = 16
    poly = [0] * (n + 1)
    for i in range(9):
        poly[16 - 2 * i] = (-1)**i * comb(16, i) * comb(32 - 2 * i, 16)

    def val(x):
        s = 0
        for c in poly[::-1]:
            s = s * x + c
        return s

    grid = [Q(j, 128) for j in range(-128, 129)]
    brackets = [(a, b) for a, b in zip(grid, grid[1:]) if val(a) * val(b) < 0]
    need(len(brackets) == 16, 'sixteen simple roots')
    roots = []
    for a, b in brackets:
        side = val(a) > 0
        for _ in range(110):
            c = (a + b) / 2
            if (val(c) > 0) == side:
                a = c
            else:
                b = c
        need(val(a) * val(b) < 0, 'root bracket')
        g = sum(i * poly[i] * a**(i - 1) for i in range(1, n + 1))
        err = (b - a) * sum(abs(c) * i * (i - 1) for i, c in enumerate(poly))
        need(abs(g) > err, 'simple root')
        lo = 2**33 / ((1 - min(a * a, b * b)) * (abs(g) + err)**2)
        hi = 2**33 / ((1 - max(a * a, b * b)) * (abs(g) - err)**2)
        roots.append((a, b, lo, hi))
    tlo = []
    thi = []
    wlo = []
    whi = []
    for j in range(21):
        for a, b, lo, hi in roots:
            tlo.append(fl((2 * j + 1 + a) / 6)[0])
            thi.append(fl((2 * j + 1 + b) / 6)[1])
            wlo.append(fl(lo / 6)[0])
            whi.append(fl(hi / 6)[1])
    t = interval(np.array(tlo), np.array(thi))
    w = interval(np.array(wlo), np.array(whi)) / PI
    need(sum_hi(w.h) < 2.23 and sum_lo(w.l) > 2.22, 'total quadrature weights')
    return t, w


def reciprocal_series():
    # d_m = derivative of (cosh(x/2)-r*sinh(x/2))^2 at zero, times 256^m
    # g_m = derivative of its inverse, times 256^m
    bins = [[comb(j, i) for i in range(1, j + 1)] for j in range(M + 1)]
    lo = np.zeros((len(rr), M + 1))
    hi = lo.copy()
    for row, t in enumerate(range(-5, 134)):
        d = [0] + [
            (-2 * t) << (8 * m - 8) if m % 2 else (2 * (128**2 + t * t)) << (8 * m - 16)
            for m in range(1, M + 1)
        ]
        g = [1]
        for j in range(1, M + 1):
            g.append(-sum(b * d[i] * g[j - i] for i, b in enumerate(bins[j], 1)))
        for j, x in enumerate(g):
            den = factorial(j) << (8 * j)

            # avoid assuming correct rounding of long integer division
            v = x / den
            a, b = dn(v), up(v)
            need(
                a.as_integer_ratio()[0] * den <= x * a.as_integer_ratio()[1]
                and b.as_integer_ratio()[0] * den >= x * b.as_integer_ratio()[1],
                'coefficient'
            )
            lo[row, j] = a
            hi[row, j] = b
    return interval(lo, hi)


def dotbox(A, B):
    # exact dyadic split with 44 bits. E=2^22, value=a1/E+a0/E^2
    E = 2.**22

    def split(a):
        y = np.floor(a.l * (E * E))
        h = np.floor(y / E)
        l = y - h * E
        c = y / (E * E)
        need(np.max(np.abs(y)) < 2**53 and np.min(l) >= 0 and np.max(l) < E, 'digit range')
        return np.ascontiguousarray(h), np.ascontiguousarray(l), c

    h, l, a = split(A)
    k, m, b = split(B)
    bound1 = int(max(E, np.abs(h).max()))
    bound2 = int(max(E, np.abs(k).max()))
    need(bound1 * bound2 * h.shape[1] < 2**53, 'exact integer dot')

    # Each of the four products is exact. Recombine by directed additions.
    s = (I(h @ k) / (2**44) + (I(l @ k) + I(h @ m)) * 2.**-66 + I(l @ m) * 2.**-88)

    # AB-ab=(A-a)B+a(B-b), using maximum column and row 1-norms
    p = up(np.max(up(A.h - a)) * np.max(sum_hi(B.mag(), axis=0)))
    q = up(np.max(up(B.h - b)) * np.max(sum_hi(abs(a), axis=1)))
    e = up(p + q)
    return interval(dn(s.l - e), up(s.h + e))


def cis(y):
    # Enclose exp(i y). First enclose the scaled lower endpoint, then
    # widen both real components by the width (sine and cosine are 1-Lipschitz).
    need(y.mag().max() < 128, 'trig range')
    a = y.l / 128
    x = interval(np.where(128 * a > y.l, dn(a), a), np.where(128 * a < y.l, up(a), a))
    v = -(x**2)
    c = I(Q(1, factorial(18)))
    s = I(Q(1, factorial(19)))
    for k in range(16, -1, -2):
        c = c * v + I(Q(1, factorial(k)))
        s = s * v + I(Q(1, factorial(k + 1)))
    err = interval(-2.**-60, 2.**-60)
    c = c + err
    s = s * x + err
    for _ in range(7):
        c, s = c**2 - s**2, 2 * (c * s)
    w = up(y.h - y.l)
    return c + interval(-w, w), s + interval(-w, w)


def negexp(x):
    need((x.h <= 0.) & (x.l >= -512.), 'exp domain')
    return 1 / exp_pos(-x, 9)


def powers(t):
    y = t / 7

    # Enclose (t/7)^j by nonnegative products.
    p = [I(np.ones_like(t.l))]
    for i in range(1, M + 1):
        p.append(p[-1] * y)
    return interval(np.stack([a.l for a in p]), np.stack([a.h for a in p]))


def parts(z, r):
    a = (1 - I(r)**2) * I(z)**2 / 4
    d = (3 / (1 - a**2 / 4)).root()
    return a, d


def log_cf(r, z, series, P, t):
    a, d = parts(z, r)
    h = d * I(z) * 7
    fac = I(1.)
    aa = a**2 / 24
    lc = []
    hc = []
    for j in range(M + 1):
        coef = (I(Q(1, (j + 2) * (j + 3))) - aa) / (j + 1)
        col = fac * series[:, j : j + 1] * coef
        if (j // 2) % 2:
            col = -col
        lc.append(col.l)
        hc.append(col.h)
        fac = fac * h
    C = interval(np.hstack(lc), np.hstack(hc))
    common = -(d * t)**2
    return [common * dotbox(C[:, i::2], P[i::2]) for i in [0, 1]]


def node_values():
    t, w = quad()
    P = powers(t)
    cf = reciprocal_series()
    co, si = cis(t[:, None] * xx[None, :])
    co = co * w[:, None]
    si = si * w[:, None]
    print('positive half t nodes', len(t.l), 'coefficient degree', M, flush=True)
    D = np.zeros((len(zz), len(rr), len(xx)))
    worst = 0.

    # Avoid losing the degree of the power series through interval re-use.
    for j in range(0, len(zz), 4):
        sl = slice(j, j + 4)
        z, r = np.broadcast_arrays(zz[sl, None], rr[None, :])
        z = z.reshape(-1, 1)
        r = r.reshape(-1, 1)
        n = len(zz[sl])
        ser = interval(np.tile(cf.l, (n, 1)), np.tile(cf.h, (n, 1)))
        re, im = log_cf(r, z, ser, P, t)
        c, s = cis(im)
        mag = negexp(re)
        J = dotbox(mag * c, co) + dotbox(mag * s, si)
        loga = log_reference(r, z, xx[None, :])
        y = J - negexp(loga)
        mid = (y.l + y.h) / 2
        rad = up(np.maximum(y.h - mid, mid - y.l)).max()
        need(Q.from_float(float(rad)) < Q('1e-9'), ('node enclosure', j, rad))
        D[sl] = mid.reshape(D[sl].shape)
        worst = max(worst, rad)
        if j % 20 == 0:
            print('z block', j, 'max node radius', worst, flush=True)
    print('node radius', worst, flush=True)
    return D
