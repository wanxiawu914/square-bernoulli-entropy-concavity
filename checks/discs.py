"""Independent exact certificate for the three complex interpolation discs.
Only rational arithmetic. Bernstein coefficients enclose Re L throughout
the real projection and squared imaginary displacement of each disc.
"""

from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import product
from collections import defaultdict


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


def exphi(t):
    check(0 <= t <= 4, 'exp range')
    return sum(t**j / factorial(j) for j in range(23)) + 2 * t**23 / factorial(23)


def coslo(t):
    check(0 <= t <= Q('1.22'), 'cosine range')
    return sum((-1)**j * t**(2 * j) / factorial(2 * j) for j in range(6))


def polynomial(root):
    # Substitute only for sqrt(3) AFTER reducing all powers by sqrt(3)^2=3.
    # The true polynomial lies between the two endpoint evaluations.
    # -log(2pi)/2 < -.9 since exp(1.8) < 6.28.
    # Entries are (degree r, degree z, Hermite order, coefficient).
    b = root / 8
    b2 = Q(3, 64)
    c0 = Q('-.0375')
    c2 = Q('.1125')
    terms = [
        (0, 0, 0, Q('-.9')),
        (1, 1, 3, b),
        (0, 2, 4, c0),
        (2, 2, 4, c2 - Q('4.5') * b2),
        (2, 2, 2, -9 * b2),
        (2, 2, 0, -3 * b2)
    ]
    for j, m, h, d0, d2 in [
        (1, 108, 24, 0, 0), (3, 126, 36, 0, 0), (5, 27, 12, Q(-2, 10), Q(3, 10))
    ]:
        terms.extend(
            [(1, 3, j, b * (d0 - h * c0) / 2), (3, 3, j, b * (d2 - h * c2 + m * b2) / 2)]
        )
    p = defaultdict(Q)
    p[(0, 0, 2)] = -Q(1, 2)
    for i, j, h, a in terms:
        for k in range(h // 2 + 1):
            c = Q(factorial(h) * (-1)**k, 2**k * factorial(k) * factorial(h - 2 * k))
            p[i, j, h - 2 * k] += a * c
    return p


def bernstein(p, axis, rect):
    # For one complex variable real + i*imag, expand Re L in
    # (real r, real z, real x, imag^2) by the binomial theorem.
    q = defaultdict(Q)
    for key, c in p.items():
        for k in range(key[axis] // 2 + 1):
            powers = list(key) + [k]
            powers[axis] -= 2 * k
            q[tuple(powers)] += c * comb(key[axis], 2 * k) * (-1)**k

    # For a monomial y^m on [a,b], its Bernstein coefficient at index j
    # in degree n is sum_{i<=j} C(m,i)a^(m-i)(b-a)^i C(j,i)/C(n,i).
    for ax, (a, b) in enumerate(rect):
        n = max(e[ax] for e in q)
        transform = [
            [
                sum(
                    comb(m, i) * a**(m - i) * (b - a)**i * Q(comb(j, i), comb(n, i))
                    for i in range(min(m, j) + 1)
                )
                for j in range(n + 1)
            ]
            for m in range(n + 1)
        ]
        out = defaultdict(Q)
        for key, c in q.items():
            for j, w in enumerate(transform[key[ax]]):
                out[key[:ax] + (j,) + key[ax + 1 :]] += c * w
        q = out
    return max(q.values())


def certify(p, axis, rect, depth=0):
    value = bernstein(p, axis, rect)
    if value < 0:
        return value, 1
    check(depth < 12, 'subdivision limit')
    j = (2, 2, 0, 1)[depth % 4]
    a, b = rect[j]
    m = (a + b) / 2
    aa, bb = [
        certify(p, axis, rect[:j] + [ab] + rect[j + 1 :], depth + 1)
        for ab in [(a, m), (m, b)]
    ]
    return max(aa[0], bb[0]), aa[1] + bb[1]


def discs():
    dr, dz, dx = map(Q, ['.12', '.016', '.5'])
    root = (Q('1.732'), Q('1.733'))
    check(root[0]**2 < 3 < root[1]**2 and exphi(Q('1.8')) < Q('6.28'), 'constants')
    proj = [(Q('-.04'), Q('1.04')), (Q('.08'), Q('.20')), (Q('-10.2'), Q('10.2'))]
    for i, rad in enumerate((dr, dz, dx)):
        rect = proj.copy()
        a, b = rect[i]
        rect[i] = (a - rad, b + rad)
        rect.append((Q(0), rad**2))
        results = [certify(polynomial(t), i, rect) for t in root]
        top = max(t[0] for t in results)
        check(top < 0, 'upper bound')
        print(
            'PASS Re L < 0 on', 'rzx'[i], 'disc, boxes', sum(t[1] for t in results),
            'upper millionths', -(-top * 10**6 // 1)
        )
    A = Q('.015')
    r = Q('1.04')
    z = Q('.20')
    d = Q('1.733')
    check((1 + dr * (2 * r + dr)) * (z + dz)**2 / 4 < A, 'alpha')
    w = A * A / 4
    check(3 / (1 - w) < d * d and 3 < 4 * (1 - w)**3, 'square root')
    h = Q('1.22')
    delta = Q('.00012')
    check(2 * w < delta and d * z * 7 / 2 < h, 'd,y')
    for eta, t0, m in [
        (delta * z * 7 / 2, dr * h, r + dr), ((d * dz + delta * z) * 7 / 2, 0, r)
    ]:
        check(t0 + m * exphi(eta) * eta < Q('.15'), 'denominator perturbation')

    def lower(t):
        return coslo(h * t) - Q('.15') * t

    check(lower(Q(1)) > Q('.19'), 'real denominator')
    left = Q('.3')
    a = lower(left)
    b = 1 + Q('.15') * left
    c = (r * h + Q('.15')) * left
    check(a > c > 0, 'near zero')
    keep = (1 - (1 - left)**3) * (a * a - c * c) / (b * b + c * c)**2 / 6
    for right in map(Q, ['.5', '.7', '.85', '1']):
        keep -= ((1 - left)**3 - (1 - right)**3) / (48 * lower(right)**2)
        left = right
    check(
        3 * keep - (3 * w / (1 - w) / 6 + d * d * A * A / 24) / Q('.19')**2 > Q('.059'),
        'decay'
    )
    check(1 + 7 * exphi(7 * dx) / Q('3.14') < 100, 'G')

    # At a cell midpoint the six paired factors are precisely these.
    fixed = prod(Q(2 * j + 1, 2)**2 for j in range(6))
    lag = Q('1.69')

    def error(M, radii):
        return M * fixed * sum(
            lag**j / (n * R)**12
            for j, (n, R) in enumerate(zip([128, 1024, 32], radii))
        )

    old = error(200, list(map(Q, ['.03', '.004', '.2'])))
    new = error(100, [dr, dz, dx])
    total = new + Q('2.01e-7') + lag**3 * Q('1.1e-9')
    check(old > Q('.91') and new < Q('5.4e-8') and total < Q('2.603e-7'), 'budget')
    print(
        'Old radii, Cauchy upper estimate without erroneous factorial, in millionths:',
        old * 10**6 // 1,
        -(-old * 10**6 // 1)
    )
    print(
        'PASS interpolation / total upper in 1e-12:',
        -(-new * 10**12 // 1),
        -(-total * 10**12 // 1)
    )


if __name__ == '__main__':
    discs()
