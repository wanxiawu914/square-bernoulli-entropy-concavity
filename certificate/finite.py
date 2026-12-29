"""Continuum check for the odd weights 1,3,...,2n-1, 1 <= n <= 200.

Requires Python and NumPy with ordinary IEEE binary64 basic operations.
The analytic endpoint, interpolation and rounding bounds are given in
docs/finite-and-sparse.md. No use of a numerical logarithm library.
"""

import sys
from fractions import Fraction as Q
from math import factorial

import numpy as np

LIMIT = 200
DEN = 16384
NODES = np.array([*range(1, 65), *range(72, DEN // 2 + 1, 8)], dtype=np.int64)
FLOOR = 2.0**-60
LOG2 = 0.6931471805599453
BATCH = 4


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def constants():
    require(LIMIT == 200 and DEN == 16384 and FLOOR == 2.0**-60, "finite parameters")
    require(np.finfo(np.float64).nmant == 52, "binary64 required")
    require(np.finfo(np.float64).tiny == 2.0**-1022, "exponent range")
    require(np.geterr()['over'] == 'raise', 'overflow checks')
    z = Q(1, 3)
    s = sum(2 * z**k / k for k in range(1, 42, 2))
    require(
        abs(Q.from_float(LOG2) - s) + 2 * z**43 / (43 * (1 - z * z)) < Q(1, 2**52), "log 2"
    )
    require(2 * z**19 / (19 * (1 - z * z)) < Q(11, 10**11), "log tail")
    # For 0 <= m*eps < 1, (1+eps)^m - 1 <= m*eps/(1-m*eps).
    eps = Q(1, 2**52)
    require(800 * eps / (1 - 800 * eps) < Q(1, 2**41), "recurrence error")
    require(10**202 < 2**(1022 - 300), "absolute error in recurrence")
    require(4 * LIMIT**2 * (LIMIT**2 + 1) * Q(FLOOR) < Q("1e-8"), "clipping")
    require(2 * LIMIT**2 * Q("1e-9") + (LIMIT**2 + 1) * Q(1, 2**180) < Q(".000081"),
            "sum of local errors")
    summation = 201 * LIMIT**2 * 40005 * eps / (1 - 40005 * eps) + Q(1, 2**900)
    require(summation < Q(".00008"), "summation error")
    require(Q(".000081") + Q(".00008") + Q("1e-8") < Q(".001"), "node allowance")
    require(NODES[-1] * 2 == DEN and (np.diff(NODES) > 0).all(), 'grid ends')
    require(
        (NODES[1:] <= 2 * NODES[:-1]).all() and LIMIT * 16 * NODES[0] <= DEN, 'grid start'
    )

    # Bounds for the fourth derivative in the note, using log(40001)<11.
    require(sum(Q(11)**j / factorial(j) for j in range(18)) > 40001, 'support')
    for m, c, root in [(4, 128, 4), (64, 300, 12)]:
        require(
            root**2 >= 2 * (3 + m) and 5 * 13 + 10 + 6 + 6 * root + 2 * (3 + m) < c,
            'derivative constant'
        )
    print(
        "PASS analytic constants. Python",
        sys.version.split()[0],
        "NumPy",
        np.__version__,
        flush=True
    )


def log_approx(d):
    m, e = np.frexp(d)
    m *= 2.0
    z = (m - 1.0) / (m + 1.0)
    y = z * z
    t = np.full_like(d, 1.0 / 17)
    for j in range(15, 0, -2):
        t *= y
        t += 1.0 / j
    return (e - 1) * LOG2 + (2.0 * z) * t


def evaluate(grid):
    # Arrays are mass, first and second falling-factorial moments of K
    # joint with each attainable sum. Only additions of nonnegative terms.
    p = grid[:, None].astype(np.float64) / DEN
    q = 1.0 - p
    f = np.ones((len(grid), 1), dtype=np.float64)
    a = np.zeros_like(f)
    b = np.zeros_like(f)
    result = np.empty((LIMIT + 1, len(grid)), dtype=np.float64)
    for n in range(1, LIMIT + 1):
        w = 2 * n - 1
        new = np.zeros((3, len(grid), n * n + 1), dtype=np.float64)
        new[0, :, :-w] = q * f
        new[1, :, :-w] = q * a
        new[2, :, :-w] = q * b
        new[0, :, w:] += p * f
        new[1, :, w:] += p * (a + f)
        new[2, :, w:] += p * (b + 2.0 * a)
        f, a, b = new
        d = np.maximum(f, FLOOR)
        c = (b - (2 * (n - 1) * p) * a) + ((n * (n - 1) * p) * p) * f
        term = c * log_approx(d) + a * (a / d)
        r = n * p[:, 0]
        result[n] = np.sum(term, axis=1) - r * r
    return result[1:]


def run():
    np.seterr(under='ignore', divide='raise', over='raise', invalid='raise')
    constants()
    values = np.empty((LIMIT, len(NODES)), dtype=np.float64)
    for first in range(0, len(NODES), BATCH):
        ids = slice(first, first + BATCH)
        values[:, ids] = evaluate(NODES[ids])
        if first % (BATCH * 16) == 0:
            print('grid', first + len(NODES[ids]), 'of', len(NODES), flush=True)
    require(np.isfinite(values).all(), 'nonfinite value')

    # Reserve 0.001 for rounding and a factor of four for rescaling.
    # H'' is interpolated, while the node reports -u^2 H''.
    # Pay for the variation of u explicitly. All comparisons are rational.
    worst = None
    total = 0
    for n, row in enumerate(values, 1):
        margins = []
        for j in range(len(NODES) - 1):
            l, r = int(NODES[j]), int(NODES[j + 1])
            if n * 16 * r <= DEN:
                continue
            require(n * 32 * l >= DEN, 'lower endpoint')
            c = 128 if 4 * n * l * (DEN - l) >= DEN * DEN else 300
            ratio = Q(r * (DEN - r), l * (DEN - l))
            rhs = Q(c * n * n * (r - l)**2, 8 * DEN**2) * ratio**2
            lhs = Q.from_float(float(min(row[j], row[j + 1])))
            margin = lhs - rhs
            require(margin > Q('.001') + 4 * Q('.0138'), (n, l, r, float(margin)))
            margins.append((margin, n, l, r))
        total += len(margins)
        item = min(margins)
        if worst is None or item < worst:
            worst = item
        print(
            'n=%3d cells=%3d min_margin=%.8f at [%d,%d]/%d'
            % (n, len(margins), float(item[0]), item[2], item[3], DEN)
        )
    print('PASS', LIMIT, 'lengths,', total, 'cells,', len(NODES), 'nodes per length.')
    print('Smallest margin before node rounding allowance:', worst)


if __name__ == '__main__':
    run()
