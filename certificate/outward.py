"""Small interval operations. Only binary64 +, -, *, /, sqrt and adjacent numbers.
All endpoint arrays consist of exact dyadic numbers. No elementary library
function is trusted for its last-bit accuracy.
"""

from fractions import Fraction as Q
from math import factorial

import numpy as np


def need(ok, message):
    if not np.all(ok):
        raise ArithmeticError(message)


def start():
    np.seterr(divide='raise', invalid='raise', over='raise', under='ignore')
    need(np.finfo(np.float64).nmant == 52, 'binary64')
    need(np.nextafter(1., np.inf) == 1 + 2.**-52, 'next up')
    need(
        np.nextafter(0., 1.) > 0 and np.nextafter(0., 1.) * 2 > np.nextafter(0., 1.),
        'subnormals'
    )
    unit = np.float64(1)
    need(
        unit + 2.**-53 == unit
        and unit - 2.**-54 == unit
        and unit + 3 * 2.**-53 == unit + 2.**-51,
        'round to nearest, ties to even'
    )
    need(np.sqrt(np.float64(2.25)) == 1.5, 'sqrt')
    need(np.float64(2**-1022) / 2 == 2**-1023, 'gradual underflow')


def dn(a):
    return np.nextafter(a, -np.inf)


def up(a):
    return np.nextafter(a, np.inf)


def pwr_up(x, k):
    # nonnegative
    y = 1.
    while k:
        if k & 1:
            y = up(y * x)
        k //= 2
        if k:
            x = up(x * x)
    return y


def fl(x):
    # x is a rational, scalar version
    v = float(x)
    return (
        v if Q.from_float(v) <= x else float(dn(v)),
        v if Q.from_float(v) >= x else float(up(v))
    )


def interval(a, b):
    x = object.__new__(I)
    x.l = a
    x.h = b
    return x


class I:
    __slots__ = ('l', 'h')
    __array_priority__ = 10000

    def __init__(self, x):
        if isinstance(x, I):
            self.l, self.h = x.l, x.h
        elif isinstance(x, (Q, str)):
            self.l, self.h = fl(Q(x))
        else:
            if isinstance(x, int):
                need(abs(x) <= 2**53, 'integer conversion')
            if isinstance(x, np.ndarray):
                need(x.dtype == np.float64, 'float64 required')
            self.l = self.h = x if isinstance(x, np.ndarray) else float(x)

    def __add__(x, y):
        if type(y) != I:
            y = I(y)
        return interval(dn(x.l + y.l), up(x.h + y.h))

    __radd__ = __add__

    def __sub__(x, y):
        if type(y) != I:
            y = I(y)
        return interval(dn(x.l - y.h), up(x.h - y.l))

    def __neg__(x):
        return interval(-x.h, -x.l)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if type(y) != I:
            y = I(y)
        a = x.l * y.l
        b = x.l * y.h
        c = x.h * y.l
        d = x.h * y.h
        return interval(
            dn(np.minimum(np.minimum(a, b), np.minimum(c, d))),
            up(np.maximum(np.maximum(a, b), np.maximum(c, d)))
        )

    __rmul__ = __mul__

    def __truediv__(x, y):
        if type(y) != I:
            y = I(y)
        need(y.l > 0, 'positive denominator')
        return x * interval(dn(1. / y.h), up(1. / y.l))

    def __rtruediv__(x, y):
        return I(y) / x

    def __pow__(x, n):
        if type(n) is not int or n < 0:
            raise ValueError("Expected a nonnegative integer power")
        if n == 0:
            return I(1.)
        if n == 1:
            return x
        t = x**(n // 2)
        a = t.l * t.l
        b = t.h * t.h
        y = interval(
            np.where((t.l <= 0) & (t.h >= 0), 0., dn(np.minimum(a, b))), up(np.maximum(a, b))
        )
        return y if n % 2 == 0 else y * x

    def root(x):
        need(x.l >= 0, 'sqrt domain')
        return interval(np.maximum(0., dn(np.sqrt(x.l))), up(np.sqrt(x.h)))

    def mag(x):
        return np.maximum(-x.l, x.h)

    def __getitem__(x, index):
        return interval(x.l[index], x.h[index])

    def __repr__(x):
        return '[%s,%s]' % (x.l, x.h)


def exp_small(x):
    # 0<=x<=1. 2/19! < 2^-55
    a = x.l
    b = x.h
    need((a >= 0) & (b <= 1), 'small exp')
    l = 1.
    h = 1.
    for k in range(18, 0, -1):
        l = dn(1. + dn(dn(a * l) / k))
        h = up(1. + up(up(b * h) / k))
    return interval(l, up(h + 2.**-55))


def exp_pos(x, steps):
    m = 2.**(-steps)
    a, b = x.l * m, x.h * m
    # A binary shift can lose bits if its result is subnormal.
    if steps:
        a = np.where(a / m > x.l, dn(a), a)
        b = np.where(b / m < x.h, up(b), b)
    y = exp_small(interval(a, b))
    l = y.l
    h = y.h
    for _ in range(steps):
        l = dn(l * l)
        h = up(h * h)
    return interval(l, h)


def log12(x):
    # log on [1,2]. 2 atanh((x-1)/(x+1)).
    need((x >= 1.) & (x <= 2.), 'log mantissa')
    w = (I(x) - 1) / (I(x) + 1)
    p = w**2
    y = I(Q(1, 33))
    for j in range(31, 0, -2):
        y = I(Q(1, j)) + p * y
    return 2 * w * y + interval(0., 2.**-58)


LN2 = log12(2.)


def log_pos(x):
    need(x > 0, 'log range')
    m, e = np.frexp(x)
    return log12(2 * m) + LN2 * (np.asarray(e, dtype=np.float64) - 1.)


def expq(t, hi=False):
    # Rational bounds covering the larger scalar exponents via scaling
    t = Q(t)
    if t < 0:
        return 1 / expq(-t, not hi)
    n = max(1, (t.numerator + t.denominator - 1) // t.denominator)
    u = t / n
    y = Q(1)
    for j in range(26, 0, -1):
        y = 1 + y * u / j
    if hi:
        y += 2 * u**27 / factorial(27)
    return y**n


def sum_hi(x, axis=-1):
    # Explicit pairwise tree, no dependence on NumPy summation algorithm.
    a = np.moveaxis(x, axis, -1)
    while a.shape[-1] > 1:
        n = a.shape[-1] // 2
        s = up(a[..., : 2 * n : 2] + a[..., 1 : 2 * n : 2])
        a = s if a.shape[-1] == 2 * n else np.concatenate((s, a[..., -1:]), axis=-1)
    return a[..., 0]


def sum_lo(x, axis=-1):
    return -sum_hi(-x, axis)
