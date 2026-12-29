"""All n>=201, 26.9<=v<=128. Continuous (r,z,x) enclosure."""

from fractions import Fraction as Q
from math import comb

import numpy as np

from .fourier import H, R, X, Z, coeff, hermite, negexp, node_values, rr, xx, zz
from .outward import (I, dn, exp_pos, expq, fl, interval, log_pos, need, start, sum_hi, up)


def lagrange():
    grid = range(-5, 7)
    n = 11
    table = []
    for j in grid:
        poly = [Q(1)]
        for m in grid:
            if m == j:
                continue
            poly = [(b - m * a) / (j - m) for a, b in zip(poly + [0], [0] + poly)]
        table.append(
            [
                sum(poly[k] * Q(comb(i, k), comb(n, k)) for k in range(i + 1))
                for i in range(n + 1)
            ]
        )
    L = max(sum(abs(x) for x in row) for row in zip(*table))
    W = []
    for j in range(-4, 6):
        w = max(
            abs(
                sum(Q(max(0, k - j)) * t[i] for k, t in zip(grid, table))
                - Q(i, n) * max(0, 1 - j)
                - (1 - Q(i, n)) * max(0, -j)
            )
            for i in range(12)
        )
        W.append(fl(w)[1])
    need(L < Q('1.69'), 'operator norm')
    print('Lagrange norm upper', L, 'hinge coefficients sum up to', sum_hi(np.array(W)))
    return W


def polybox(value, axis, W):
    # Exact Lagrange polynomial on the centre cell, expressed in terms of
    # two central values and ten second differences (hinge functions).
    l = value.l
    h = value.h

    def s(v, k):
        return v[(slice(None),) * axis + (slice(k, v.shape[axis] + k - 2),)]

    dif = up(up(s(h, 0) + s(h, 2)) - 2 * s(l, 1))
    rev = up(2 * s(h, 1) - dn(s(l, 0) + s(l, 2)))
    y = np.maximum(dif, rev)
    cells = l.shape[axis] - 11

    def part(v, k):
        return v[(slice(None),) * axis + (slice(k, k + cells),)]

    a = np.minimum(part(l, 5), part(l, 6))
    b = np.maximum(part(h, 5), part(h, 6))
    for j, e in enumerate(W):
        radius = up(e * part(y, j))
        a = dn(a - radius)
        b = up(b + radius)
    return interval(a, b)


def logbox(r, z, x):
    # h(x+w)=sum binomial(j,m) h_{j-m}(x) w^m.
    # The individual coefficient magnitudes are monotone in r,z>=0.
    a = coeff(r, z)
    b = coeff(r + 1 / R, z + 1 / Z)
    mid = x + .5 / X
    h = hermite(mid)
    ans = -interval(x, x + 1 / X)**2 / 2
    for j in range(6):
        e = sum(
            (I(comb(j, m)) * h[j - m].mag() * (.5 / X)**m for m in range(1, j + 1)), I(0.)
        )
        f = interval(np.minimum(a[j].l, b[j].l), np.maximum(a[j].h, b[j].h))
        ans = ans + f * (h[j] + interval(-e.h, e.h))
    return ans


def gap(box, r, z, x):
    # Analytic + quadrature + node error on sigma P-exp(L)
    eps = I('0.000001').h
    lo = np.maximum(0., up(eps - box.l))
    hi = np.maximum(0., up(eps + box.h))
    w = logbox(r[..., None], z[..., None], x)
    need(np.all(w.h < 0), 'negative log reference')
    inv = exp_pos(I(-w.l), 9).h
    pos = up(hi * up(1. + log_pos(up(1. + up(hi * inv))).h))
    c = fl(4 / expq(2))[1]
    neg = np.minimum(up(c * negexp(I(w.h)).h), up(up(lo * lo) * inv))
    v = 1 / (I(z)**2)
    width = I(Q(1, X) + Q(1, 1200))
    p1 = (v + .25) * I(sum_hi(pos)) * width
    p2 = I('1.415') * v * (I(sum_hi(neg)) * width).root()
    U = (1 - (I(r) + 1 / R)**2) / 4
    rs = (I(r) + 1 / R)**2
    A = I('9.04') * np.maximum(0., (1 - 6 * U).h) + 6 * rs + I('.04')
    base = U + I('.47') * I(r)**2 - (I('.0375') + I('.09844') * rs) * A * (I(z) + 1 / Z)**2
    g = (base - p1 - p2).l
    need(np.isfinite(g), 'finite bound')
    return np.stack([g, base.l, p1.h, p2.h, r + 0 * z, z + 0 * r], axis=-1)


def run():
    start()
    need((R, Z, X, H) == (128, 1024, 32, 5), 'grid constants')
    for axis, scale, left, right in [(rr, R, 0, 128), (zz, Z, 90, 198), (xx, X, -320, 320)]:
        need(
            np.array_equal(axis * scale, np.arange(left - H, right + H + 1)),
            'grid and stencil'
        )
    need(Q(90, 1024)**2 * 128 <= 1 and Q(198, 1024)**2 * Q('26.9') >= 1, 'z bounds')
    need(rr[H] == 0 and rr[-H - 1] == 1 and xx[H] == -10 and xx[-H - 1] == 10, 'faces')
    W = lagrange()
    D = node_values()
    need(D.shape == (119, 139, 651), 'node grid coverage')
    r = rr[5:-6][None, :, None]
    x = xx[5:-6][None, None, :]
    rows = []
    for i in range(0, 108, 4):
        y = I(D[i : i + 15])
        for a in (0, 1, 2):
            y = polybox(y, a, W)
        z = zz[i + 5 : i + 9, None]
        v = gap(y, r[:, :, 0], z, x)
        rows.append(v.reshape(-1, 6))
        if i % 20 == 0:
            print('intervals', i, 'gap', v[:, :, 0].min(), flush=True)
    rows = np.concatenate(rows)
    need(rows.shape == (128 * 108, 6), 'cover')
    for j in range(8):
        a = rows[(rows[:, 4] >= j / 8) & (rows[:, 4] < (j + 1) / 8)]
        need(len(a) == 16 * 108, 'strip size')
        print(
            'r bin',
            j,
            '/8, raw floor in millionths',
            int(np.floor(dn(a[:, 0].min() * 1000000.))),
            flush=True
        )
    m = rows[:, 0].min()
    need(Q.from_float(float(m)) - Q('.004') > Q('.07056'), 'residual margin')
    print(
        'min before tail',
        m,
        'after all debits, lower millionths',
        int((Q.from_float(float(m)) - Q('.004')) * 10**6 // 1)
    )
    print('PASS variance band', D.size, 'nodes', 128 * 108 * 640, 'cells, F > .07056')


if __name__ == '__main__':
    run()
