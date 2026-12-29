"""Exact rational certificate for n >= 201 and 1/16 <= np <= 5/2.
All inequalities and the reported lower bound use rational arithmetic.
"""

from fractions import Fraction as Q
from math import factorial, prod

N = 201
DEN = 1024
GRID = range(DEN // 16, DEN * 5 // 2)


def check(test, note):
    if not test:
        raise ArithmeticError(note)


def exp_lower(t, count=45):
    # Lower bound, valid for t >= 0.
    check(isinstance(t, Q) and t >= 0, "nonnegative rational exponent required")
    v = Q(1)
    for j in range(count, 0, -1):
        v = 1 + t * v / j
    return v


def exp_upper(t, count=45):
    check(0 <= t < count + 2, "exp series")
    return exp_lower(t, count) + t**(count + 1) / factorial(count + 1) / (1 - t / (count + 2))


def log_lo(t):
    # Returns a rational lower bound for log(t), rounded down to 1e-10.
    check(t > 0, "logarithm domain")
    e = t.numerator.bit_length() - t.denominator.bit_length()
    y = t / Q(2)**e
    if y < 1:
        e -= 1
        y *= 2
    z = (y - 1) / (y + 1)
    v = sum(2 * z**j / j for j in range(1, 20, 2))
    return Q(int(v * 10**10) + e * (6931471805 if e >= 0 else 6931471806), 10**10)


def coefficients():
    for k in range(1, 31):
        lower = prod(1 - Q(j, N) for j in range(k)) / factorial(k)
        yield k, lower, log_lo(lower / k), log_lo(2 * (1 - Q(k - 1, N)))


COEFFICIENTS = tuple(coefficients())


def cell_bound(j):
    """Lower bound on F for j/1024 <= np <= (j+1)/1024, n >= 201."""
    check(j in GRID, "sparse cell outside the grid")
    l, r = Q(j, DEN), Q(j + 1, DEN)
    x = r / (1 - r / N)
    exp_neg = Q(10**14 // exp_upper(x, 24), 10**14)
    flo = log_lo(l)
    res = Q(3, 4) * l * (1 - r / N) + l * l * Q(200, 201) * exp_neg * (Q('5.3') - x)
    res -= Q(1, 10**10)
    for k, lower, clog, parity in COEFFICIENTS:
        # An integer zero here would make 0 / N a binary64 value.
        w = k * (k - 1) + r * r - 2 * k * l + max(Q(0), 2 * k * l - r * r) / N
        if w <= 0:
            res -= w * lower * l**k * exp_neg * parity
        else:
            t = l - max(Q(0), k * r - Q(k * (k - 1), 2)) / N
            hi = r**k / factorial(k) / exp_lower(t, 17)
            g = clog + k * flo - x
            check(g < 0, 'log b/k')
            res += w * hi * g
    check(isinstance(res, Q), 'non-rational sparse bound')
    return res


def sparse():
    check(log_lo(Q(2)) == Q(6931471805, 10**10), 'log2')
    z = Q(1, 3)
    s = sum(2 * z**j / j for j in range(1, 20, 2))
    check(
        Q(6931471805, 10**10) <= s
        < s + 2 * z**21 / (21 * (1 - z * z))
        < Q(6931471806, 10**10),
        'log sides'
    )
    check(exp_upper(Q('5.3')) < 201, 'log201')
    check(2 * 31**4 * Q(3)**31 / factorial(31) < Q(1, 10**10), 'series tail')
    check(len(GRID) == 2496, 'sparse coverage')
    value, index = min((cell_bound(j), j) for j in GRID)
    check(value > Q(1, 100), ('sparse interval', index))
    print(
        'PASS sparse:',
        len(GRID),
        'intervals. Minimum lower bound in billionths:',
        value * 10**9 // 1,
        'at left numerator',
        index
    )


if __name__ == '__main__':
    sparse()
