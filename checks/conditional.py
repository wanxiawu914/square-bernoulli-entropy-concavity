"""Compare every cell touching the actual conditional law with an integer
count. This checks selected integer lengths, not the infinite extension."""

from fractions import Fraction as Q
from math import comb

import numpy as np

from certificate import low
from .integer_points import terms, require


def bin_for(n):
    x = Q(1, n)
    for t, D, lo, hi in [(80, 384, 0, 40), (96, 384, 48, 72), (128, 512, 96, 128)]:
        for j in range(lo, hi):
            a = j / (201 * t)
            b = (j + 1) / (201 * t)
            if j + 1 == t:
                b = float(np.nextafter(b, np.inf))
            if Q(a) <= x <= Q(b):
                return a, b, D
    raise ArithmeticError(n)


def test(n, tab, err):
    a, b, D = bin_for(n)
    gl, gu = low.densities(tab, err, a, b, D)

    # Check that the true binomial coefficients and the signed beta*W
    # for the exact binary64 node lie between the values used by the code.
    lam = np.array([2.5, 3.15, 7.375, 10., 16., 31.95, 32.])[:, None]
    _, bl, bu, q, _ = low.weights(lam, a, b)
    for i, point in enumerate(lam[:, 0]):
        l = Q.from_float(float(point))
        p = l / n
        bot = p.denominator**n
        h = p.numerator
        r = p.denominator - h
        num = r**n
        for k in range(85):
            if k:
                num = num * h * (n - k + 1) // (r * k)
            require(int(bl[i, k]) * bot <= num * low.B <= int(bu[i, k]) * bot, 'mass')
            z = k - l
            w = z * z - (1 - 2 * p) * z - l * (1 - p)
            target = w * num / bot
            require(Q(float(q.l[i, k])) <= target <= Q(float(q.h[i, k])), 'beta W')

    # Test both grid cells that straddle a conditional jump, using *all*
    # s with the prescribed parity and including zero-count positions.
    num_sites = 0
    compared = 0
    for k, row in terms(n):
        if k == 0:
            continue
        if k > 84:
            break
        lo = gl[k].astype(np.int64).tolist()
        hi = gu[k].astype(np.int64).tolist()
        den = comb(n, k)
        left = k * k
        end = min(k, 52) * D
        for s in range(k % 2, 2 * n * min(k, 52) + 1, 2):
            i0 = max(0, (s - 1) * D // (2 * n))
            i1 = min(end, ((s + 1) * D + 2 * n - 1) // (2 * n))
            j = (s - left) // 2
            u = row[j] if 0 <= j < len(row) else 0
            mid = n * u * low.G
            num_sites += 1
            for i in range(i0, i1):
                if not (lo[i] * den <= mid <= hi[i] * den):
                    raise ArithmeticError((n, k, s, i))
            compared += i1 - i0
    print(
        'PASS n', n, 'grid', D, 'sites', num_sites, 'cell intersections', compared, flush=True
    )
    return num_sites, compared


if __name__ == '__main__':
    low.start()
    tab = low.spline()
    err = low.spectral()
    out = [test(n, tab, err) for n in (201, 202, 267, 268, 401, 402, 403, 1009)]
    totals = tuple(map(sum, zip(*out)))
    require(totals == (9591762, 20442240), 'conditional coverage')
    print('PASS conditional sites / intersections', *totals)
