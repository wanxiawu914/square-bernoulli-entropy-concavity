"""Independent test: count subsets by size and odd sum, evaluate entropy
curvature at exact rational parameters using big integers, no NumPy.
The tests are spot checks, not the continuous proof.
"""

from math import comb
from fractions import Fraction as Q


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


S = 1 << 88


def logunit(y, d):
    # 1<= y/d <= 2; atanh, retaining powers 1 through 51.
    # Each fixed-point power is rounded DOWN with error < 2 units by
    # induction (multiply by z^2<=1/9). Including the quotient, each
    # summand before multiplication by two is short by <3 units.
    require(d <= y <= 2 * d, 'mantissa')
    v = (y - d) * S // (y + d)
    step = (v * v) // S

    # step = floor(v^2/S); error wrt S*z^2 < 1+2/3.
    # iteration loss in units < 1+5/9 + previous/9 <2.
    power = v
    total = v
    for j in range(3, 52, 2):
        power = (power * step) // S
        total += power // j
    return 2 * total, 2 * total + 160


require(Q(2 * S, 53 * 3**53) * Q(9, 8) < 2, 'series remainder')
l2, h2 = logunit(2, 1)


def logint(y):
    e = y.bit_length() - 1
    a, b = logunit(y, 1 << e)
    return a + e * l2, b + e * h2


def terms(n):
    # Q(n,k)=Q(n,k-1)(1-z^(n-k+1))/(1-z^k)
    # reflect for k>n/2. Only integer coefficients occur.
    row = [1]
    yield 0, row
    for k in range(1, n // 2 + 1):
        L = (n - k) * k + 1
        step = n - k + 1
        half = (L + 1) // 2
        a = row[:half] + [0] * max(0, half - len(row))
        for j in range(step, half):
            a[j] -= row[j - step]
        for j in range(k, half):
            a[j] += a[j - k]
        row = a + a[: L - half][::-1]
        require(sum(row) == comb(n, k) and min(row) > 0 and len(row) == L, ('row', n, k))
        yield k, row


def raw(n, a, b):
    # Determine coefficients of h^0,h^1,h^2 in
    # prod[(b-a-h)+(a+h)x^(2j-1)]. P^(j)=j!*b^(j-n) times them.
    require(n >= 1 and 0 < a < b, 'point outside the open domain')
    r = b - a
    c0 = [0] * (n * n + 1)
    c1 = c0[:]
    c2 = c0[:]
    for k, row in terms(n):
        for m in ([k, n - k] if 2 * k != n else [k]):
            g = a**m * r**(n - m)
            d = g * m // a - g * (n - m) // r
            e = (
                g * comb(m, 2) // (a * a)
                + g * comb(n - m, 2) // (r * r)
                - g * m * (n - m) // (a * r)
            )
            for s, count in enumerate(row):
                j = m * m + 2 * s
                c0[j] += g * count
                c1[j] += d * count
                c2[j] += e * count
    D = b**n
    require(sum(c0) == D and sum(c1) == sum(c2) == 0, 'mass derivatives')
    require(sum(j * c for j, c in enumerate(c0)) == n * n * a * (D // b), 'mean')
    require(sum(j * c for j, c in enumerate(c1)) == n * n * (D // b), 'mean derivative')

    # sum c2=0 exactly, so log(b^n) drops out.
    low = high = 0
    for y, g, h in zip(c0, c1, c2):
        if not y:
            require(g == h == 0, 'absent')
            continue
        l, u = logint(y)
        q, rem = divmod(S * g * g, y)
        low += 2 * h * (l if h >= 0 else u) + q
        high += 2 * h * (u if h >= 0 else l) + q + bool(rem)

    # F = a^2*(b-a)^2/b^(n+2) * sum (2*c2*log c0+c1^2/c0)
    scale = Q((a * r)**2, b * b * D * S)
    return low * scale, high * scale


def run():
    cases = [
        (1, 1, 2), (3, 1, 3), (7, 2, 5), (16, 1, 256), (171, 5, 16384),
        (171, 6, 16384), (200, 1, 2), (201, 1, 3216), (201, 5, 402),
        (201, 32, 201), (201, 31, 201), (201, 1, 2), (256, 1, 8), (402, 16, 201),
        (511, 1, 2), (512, 1, 2), (513, 1, 2)
    ]
    for n, a, b in cases:
        l, h = raw(n, a, b)
        require(h - l < Q(1, 10**16), 'accuracy')
        require(l > Q(3 * a * (b - a), 100 * b * b), 'claimed constant')
        print(
            n, str(Q(a, b)), 'F in units 1e-12:', l * 10**12 // 1,
            -(-h * 10**12 // 1), flush=True
        )
    print('PASS', len(cases), 'independent exact point enclosures')


if __name__ == '__main__':
    run()
