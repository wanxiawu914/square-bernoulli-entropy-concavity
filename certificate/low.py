"""All n>=201, 2.5<=lambda<=32. Python 3 + NumPy, no libm estimates."""

from fractions import Fraction as Q
from math import factorial

import numpy as np

from .counts import G, M, N, densities, spectral, spline
from .outward import (
    I, LN2, dn, exp_pos, expq, interval, log12, log_pos, need, start, sum_lo, up
)

B = 2**29
L = 2**16

# Two half-axis smoothing debits, directly included at the end.
EPS = 2.**-30
SM = int(EPS * G * B)
LP = 16


def lookup():
    # table floor/ceil bounds on log of positive integer/(B*G)
    m = 2**LP
    v = log12(1. + np.arange(m + 1, dtype=float) / m)
    l = []
    h = []
    for e in range(21, 54):
        s = LN2 * (e - 51)
        l.append(np.floor((v[:-1] + s).l * L))
        h.append(np.ceil((v[1:] + s).h * L))
    return np.concatenate(l), np.concatenate(h)


def logtab(x, t):
    # exponent/mantissa are read as bit fields only
    need(x.min() >= 2**21 and x.max() < 2**53, 'log table input range')
    index = (x.view(np.int64) >> (52 - LP)) - ((1023 + 21) << LP)
    return t[index]


def log_beta0(lam, t):
    # log(1-t*lam)/t, t*lam<=.16
    z = I(lam) * t
    need(z.h < .16, 'p')
    s = I(Q(1, 19))
    for j in range(18, 0, -1):
        s = I(Q(1, j)) + z * s
    return -I(lam) * (s + interval(0., 2.**-53))


def weights(lam, a, b):
    k = np.arange(M + 1, dtype=float)[None, :]
    l = I(lam)
    t = (a + b) * .5
    delta = up(max(t - a, b - t))
    v = l * (1 - b * l)
    log0 = log_beta0(lam, t)
    p = exp_pos(-log0, 6)
    bet = [1 / p]
    for j in range(1, M + 1):
        bet.append(bet[-1] * ((1. - (j - 1) * I(t)) * l) / (j * (1. - t * l)))
    beta = interval(np.hstack([w.l for w in bet]), np.hstack([w.h for w in bet]))
    lk = (l - k)**2 / 2
    lo = k / 2 - lk / (1 - I(b) * np.maximum(k, lam))**2
    hi = I(k) / (2 * (1 - I(b) * k)) - lk
    e = up(np.maximum(-lo.l, hi.h) * delta)
    f = exp_pos(I(e), 0).h
    bl = dn(beta.l / f)
    bu = up(beta.h * f)
    wl = I(k * (k - 1)) + (1. - interval(a, b)) * (l * l - 2 * k * l)
    coef = interval(bl, bu) * wl
    need(bl >= 0, 'beta lower')

    # arbitrary, exact shift (dyadic). Only reduces interval widths
    shift = np.floor(log_pos(.25 / np.sqrt(v.l)).l * L)
    need((shift < 0) & (shift >= -4 * L), 'centering')
    y = log_pos(201.) + log_beta0(lam, b) - I(shift / L)
    zero = (coef[:, 0:1] * y).l
    return dn(dn(.75 * v.l) + zero), np.floor(bl * B), np.ceil(bu * B), coef, shift


def batch(lam, a, b, gl, gu, D, T):
    res, bl, bu, coef, shift = weights(lam, a, b)
    mass_sum = int(np.max(bu.sum(axis=1)))
    need(10 * mass_sum < 13 * B, 'beta total')

    # All the exact dot products below use integer-valued dyadics.
    need(int(gu.max()) * mass_sum + 3 * SM < 2**53, 'first exact dot')
    need(int(np.max(gu.sum(axis=1))) * (26 * L) < 2**53, 'second exact dot')
    for j in (1, 2):
        sl = slice(j, None, 2)
        low = np.ascontiguousarray(gl[sl])
        high = np.ascontiguousarray(gu[sl])

        # upper epsilon padding includes the k>=85 density tail
        u = logtab(bu[:, sl] @ high + 3 * SM, T[1]) - shift
        l = logtab(bl[:, sl] @ low + SM, T[0]) - shift
        need(u.max() <= 26 * L and l.min() >= -26 * L, 'log range')
        al = np.minimum(l, 0.) @ high.T + np.maximum(l, 0.) @ low.T
        au = np.minimum(u, 0.) @ low.T + np.maximum(u, 0.) @ high.T
        terms = coef[:, sl] * (interval(al, au) / (D * G * L))
        res[:, 0] = dn(res[:, 0] + sum_lo(terms.l))
    need(np.isfinite(res), 'finite')
    return res[:, 0]


def checks():
    start()
    need((N, M, LP, G, B, L) == (201, 84, 16, 2**22, 2**29, 2**16), 'grid constants')
    need(Q(14, 10) * G * Q(13, 10) * B + 3 * SM < 2**53, 'dot product budget')
    need(Q(4, 3**35 * 35) < Q(1, 2**58), 'log series')
    need(Q(2, factorial(19)) < Q(1, 2**55), 'exp series')
    need(Q('.16')**19 / (20 * Q('.84')) < Q(1, 2**53), 'beta series')
    need(Q(32, 85) * Q(86, 85)**4 < Q(1, 2), 'tail ratio')
    t = expq(53, True) * Q(32, 85)**85
    need(2 * 85**4 * t < Q('.00002') and 2 * 85 * t < Q(2, 2**30), 'k tail')

    # Rational majorants, each rounded up before summing.
    cost = 0
    for k in range(53, 85):
        c = Q(k - 32) - 6 * (Q('51.997') - Q(k, 2))**2 / k
        p = 26 * 84**2 * expq(c, True) * Q(32, k)**k
        cost += -(-p * 2**80 // 1)
    need(Q(cost, 2**80) < Q('1e-8'), 'x>52')
    need(Q('5.31') > log_pos(201.).h, 'log201')
    need(
        18 * 32 + expq(Q('-2.5'), True) * (Q('5.31') + Q('2.5') / Q('.84'))**2 < 625, 'log L2'
    )
    need(5 * 25 + 4 * Q('2.45') + 6 + 6 * Q('2.65') + 7 < 170, 'fourth derivative')
    need(G * B == 2**51 and SM == 2**21, 'exact units')


def main():
    checks()
    lam = np.arange(50., 641.)[:, None] / 20.
    need(lam[0, 0] == 2.5 and lam[-1, 0] == 32., 'endpoints')
    need((np.diff(lam[:, 0]) > 0) & (np.diff(lam[:, 0]) < .0500001), 'spacing')
    step = Q('.050001')
    ratio = 1 + step / Q('2.5')
    allowance = Q('.00002') + Q('1e-8') + Q(2 * M**3, 2**30) + 170 * step**2 * ratio**2 / 8
    err = spectral()
    tab = spline()
    T = lookup()
    print('frequency upper bounds', *[float(err[i]) for i in [5, 10, 20, 40, 84]], flush=True)
    worst = 1.
    right = 0.
    count = 0
    for div, D, st, en in [(80, 384, 0, 40), (96, 384, 48, 72), (128, 512, 96, 128)]:
        need(st / (N * div) == right, 'connected grid')
        right = en / (N * div)
        if en == div:
            right = float(up(right))
        edge = right
        for i in reversed(range(st, en)):
            a = i / (N * div)
            b = edge
            edge = a
            need(a < b, 'bin')
            gl, gu = densities(tab, err, a, b, D)
            rr = np.concatenate(
                [batch(lam[j : j + 64], a, b, gl, gu, D, T) for j in range(0, len(lam), 64)]
            )
            m = rr.min()
            worst = min(m, worst)
            count += 1
            if count % 4 == 0 or i == en - 1:
                print(
                    'bin', count, 'grid', i, div, 'min', float(m), 'lambda',
                    lam[rr.argmin(), 0], flush=True
                )
            need(Q.from_float(float(m)) > allowance, ('nonpositive', i, div, m))
    need(Q.from_float(right) >= Q(1, 201), 'end alpha')
    gap = Q.from_float(float(worst)) - allowance
    print('min rounded down', gap * 10**9 // 1, '/1e9 after all debits')
    print('lower bound on F', gap / ratio**2 * 10**9 // 1, '/1e9')
    need(count == 96 and len(lam) == 591 and gap / ratio**2 > Q('.01765'), 'final margin')
    print(
        'PASS exact products, outward enclosures,', count * len(lam), 'node boxes, F > .01765'
    )


if __name__ == '__main__':
    main()
