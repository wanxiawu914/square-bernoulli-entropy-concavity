"""Test the central Fourier boxes against exact integer generating functions.
The left side is independent of the Fourier approximation. The right side
uses the actual verified stencil. This is a test at selected (n,p) only.
"""

from fractions import Fraction as Q
from math import isqrt

import numpy as np

from certificate.band import lagrange, polybox
from certificate.fourier import (
    R, X, Z, cis, dotbox, log_cf, log_reference, negexp, powers, quad,
    reciprocal_series, rr, xx, zz
)
from certificate.outward import I, dn, interval, need, start, up


def distribution(n, a, b):
    # Base 256^w exceeds the sum of all nonnegative coefficients.
    # Multiplications by the linear factors never generate digit carries.
    den = b**n
    w = (den.bit_length() + 7) // 8
    value = 1
    for j in range(1, n + 1):
        value = (b - a) * value + ((a * value) << (8 * w * (2 * j - 1)))
    stream = value.to_bytes(w * (n * n + 1), 'little')
    return den, stream, w


def window(n, a, b):
    v = Q(n * a * (b - a), b * b)
    rr0 = Q(b - 2 * a, b)
    need(Q('26.9') <= v <= 128 and 0 <= rr0 <= 1, 'parameter range')
    iz = min(107, isqrt(Z**2 // v) - 90)
    ir = min(127, int(R * rr0))
    need(Q(iz + 90, Z)**2 <= 1 / v <= Q(iz + 91, Z)**2, 'z cell')
    need(Q(ir, R) <= rr0 <= Q(ir + 1, R), 'r cell')
    den, stream, w = distribution(n, a, b)
    bottom = n * (4 * n * n - 1) * a * (b - a)
    lo = []
    hi = []
    spos = []
    cell = []
    total = 0
    for j in range(n * n + 1):
        y = int.from_bytes(stream[j * w : (j + 1) * w], 'little')
        total += y
        shift = b * j - n * n * a
        if j == 0 or 3 * shift * shift > 100 * bottom:
            continue
        num = 3 * shift * shift * X**2
        k = isqrt(num // bottom)
        if shift < 0:
            k = -k - int(k * k * bottom < num)
        k = min(k, 10 * X - 1)
        need(-10 * X <= k < 10 * X, 'x cell')
        t = y / den
        l = float(dn(t))
        h = float(up(t))
        lu, lv = l.as_integer_ratio()
        hu, hv = h.as_integer_ratio()
        if lu * den > y * lv or hu * den < y * hv:
            raise ArithmeticError('dyadic conversion')
        lo.append(l)
        hi.append(h)
        spos.append(j)
        cell.append(k + 10 * X)
    need(total == den, 'total probability')
    sig = I(Q(bottom, 3 * b * b)).root()
    x = (I(np.array(spos, dtype=float)) - I(Q(n * n * a, b))) / sig
    prob = interval(np.array(lo), np.array(hi))
    lv = log_reference(I(rr0), 1 / I(v).root(), x)
    measured = sig * prob - negexp(lv)
    return ir, iz, np.array(cell), measured


def main():
    start()
    W = lagrange()
    t, w = quad()
    h = powers(t)
    cf = reciprocal_series()
    co, si = cis(t[:, None] * xx[None, :])
    co, si = co * w[:, None], si * w[:, None]
    total = 0
    for n, a, b in [(201, 32, 201), (201, 1, 2), (256, 1, 8), (512, 1, 2)]:
        ir, iz, cell, measured = window(n, a, b)
        z, r = np.broadcast_arrays(zz[iz : iz + 12, None], rr[None, ir : ir + 12])
        z = z.reshape(-1, 1)
        r = r.reshape(-1, 1)
        ser = interval(
            np.tile(cf.l[ir : ir + 12], (12, 1)), np.tile(cf.h[ir : ir + 12], (12, 1))
        )
        re, im = log_cf(r, z, ser, h, t)
        c, s = cis(im)
        mag = negexp(re)
        y = (
            dotbox(mag * c, co)
            + dotbox(mag * s, si)
            - negexp(log_reference(r, z, xx[None, :]))
        )
        mid = (y.l + y.h) / 2
        need(up(np.maximum(y.h - mid, mid - y.l)).max() < 1e-9, 'node width')
        box = I(mid.reshape(12, 12, -1))
        for axis in range(3):
            box = polybox(box, axis, W)
        floor = box.l[0, 0, cell]
        ceil = box.h[0, 0, cell]
        excess = max(0., up(measured.h - ceil).max(), up(floor - measured.l).max())
        need(np.isfinite(measured.l) & np.isfinite(measured.h), 'finite')
        need(Q(float(excess)) < Q('2.603e-7'), 'new density budget')
        total += len(cell)
        print(
            'PASS', n, Q(a, b), 'sites', len(cell), 'required widening <=',
            float(excess), flush=True
        )
    need(total == 208984, 'Fourier window coverage')
    print('PASS Fourier windows, positive-index sites', total)


if __name__ == '__main__':
    main()
