"""Scalar and analytic constants used by the two directed certificates."""

from fractions import Fraction as Q
from math import comb, factorial, prod

import numpy as np

from .fourier import M, PI, R, X, Z, coeff, hermite
from .outward import I, expq, interval, need, start

V = Q('26.9')
d = Q('1.733')
s = Q('5.187')


def ex(x):
    return expq(Q(x), True)


def em(x):
    return expq(Q(x))


def cosl(t, m=7):
    return sum((-1)**k * t**(2 * k) / factorial(2 * k) for k in range(m + 1))


def sincu(t, m=8):
    return sum((-1)**k * t**(2 * k) / factorial(2 * k + 1) for k in range(m + 1))


def roots():
    def atan(t):
        a = sum((-1)**i * t**(2 * i + 1) / (2 * i + 1) for i in range(35))
        return a - t**71 / 71, a

    a, b = atan(Q(1, 5))
    c, e = atan(Q(1, 239))
    mn = 16 * a - 4 * e
    mx = 16 * b - 4 * c
    need(Q.from_float(PI.l) < mn < mx < Q.from_float(PI.h), 'Machin')
    need(Q('3.14159') < mn and mx < Q('3.14160'), 'pi range')
    need(Q(2, factorial(19)) < Q(1, 2**55) and Q(1, factorial(20)) < Q(1, 2**60), 'Taylor')
    need(Q(4, 35 * 3**35) < Q(1, 2**58), 'log')
    need(32 * (1 - Q(32, 201)) > V and 32 * 2 < 201, 'overlap')
    need(s * s > V > Q('5.186')**2, 'sqrt v')
    m = Q(4, 3) - Q(1, 3 * 201**2)
    need(Q(3, 4) > Q('.866')**2 and 1 / m < Q('.867')**2 and 2 / m < Q('1.501'), 'tau')
    need(4 / m < d**2 and Q('1.732')**2 < 3 and Q('1.155')**2 > Q(4, 3), 'max weight')
    need(201**2 * m * V > 1200**2 and Q('1.155')**2 * 128 * 4 < 27**2, 'sigma')
    need(d**3 / 4 < Q('1.302') and d**4 / 5 < Q('1.81') and d**5 / 6 < 3, 'Mj')
    need((2 - Q(1, 201**2))**2 > Q('1.29')**2 * Q(4, 3)**3, 'M3 lower')
    need(Q('.867') * Q('1.302') < Q('1.13') and 4 * Q('1.81') / 201 < Q('.04'), 'T4')
    need(
        Q('1.732') / 8 * (6 * Q('.866') - Q('1.5') * Q('1.302') / V)
        - 9 * Q(3, 64) * Q('1.501') > Q('.47'),
        'T3'
    )
    need(
        10 * Q('1.29') * (Q('1.5') * V - Q('.5'))
        - 10 * Q('1.302')
        - 20 * Q('.867') * Q('1.81')
        - Q('7.5') * 3 / V > 0,
        'T5'
    )

    # Use the tangent at 1.35 for y = t - pi up to t = 1/.225.
    p = Q('3.14159')
    c = Q('1.35')
    need(cosl(c, 6) < Q('.225') and cosl(c) > Q('.218'), 'tangent')
    need(c * sincu(c) - Q('.218') * c < Q('.225') * p, 'sinc bound')
    need(
        1 - Q(7, 201)**2 / 6 > Q('.999')
        and Q('.225') / Q('.999') < Q('.23')
        and Q('3.142') / 14 < Q('.23'),
        'sinc discrete'
    )
    need(sum(Q(1, j**4) for j in range(1, 10)) + Q(1, 3 * 9**3) < Q('1.09'), 'zeta4')
    area = sum(
        (-1)**(j + 1) * 2
        * (2 * (p if j % 2 else Q('3.14160')))**(2 * j - 2)
        / (factorial(2 * j) * (2 * j - 1))
        for j in range(1, 7)
    )
    need(area > Q('.44'), 'sinc squared')
    print('PASS exact scalar constants, moments, both-frequency normalization')


def high():
    p = Q('3.14159')
    z = Q('.193')
    need(1 / V < z * z, 'z')
    c = Q('1.732') * 7 / s
    need(V * (1 - sincu(c)) - Q('.00002') * 128 > Q('18.45'), 't from 7')
    need(1 / (1 - Q('3.142')**2 / (402**2 * 6)) < Q('1.00002'), 'theta correction')
    need(
        1 / (1 - Q(20, 201)**2 / 6) < Q('1.002')
        and Q('1.002') * Q('.225') < Q('.23')
        and Q('1.002') / 8 < Q('.13')
        and Q('3.142') / 80 < Q('.04'),
        'side lobes'
    )
    b = Q('1.155')
    f = b * 6 * ex('-18.45') + b * s / p * (8 * ex(-V * Q('.77')) + 32 * ex(-V * Q('.87')))
    need(f < Q('1e-7'), 'edges')
    A = b * V * s / Q('.0196') * ex(-V * Q('.96'))
    need(A < Q('5.1e-8'), 'p>=.02')
    need(1 / Q('.96') < Q('1.05'), 'log(1-h)')
    a = Q('1.05') / Q('.98')
    B = b * s * (ex(-V * Q('.96')) * (a * V)**2 / 2 + ex(-V) * (a * V + 40 / p * (1 + a * V)))
    need(B < Q('5.1e-8'), 'p<.02')
    need(d * 7 * z / 2 < Q('1.18'), 'midpoint angle')
    c = cosl(Q('1.18'))
    need(Q('1.5') / c**4 + Q('.5') / c**2 < 200, 'fourth derivative')
    need(
        (Q(1, 1920) + Q(1, 576)) * d**4 * 200 / (201**4 * V) < Q('1.1e-10'), 'midpoint error'
    )
    need(Q('.5') - Q('1.81') * (7 * z)**2 / 24 > Q('.30'), 'real part exact')

    # 3/(8 sqrt(pi) * .30^(5/2)) < 5
    need((Q(3, 8) / 5)**2 < p * Q('.30')**5, 'Gaussian integral')
    need(5 * Q('1.1e-10') < Q('1e-9'), 'midpoint inversion')
    print('PASS high frequency and midpoint bounds')


def analytic():
    # Extended real grid and one complex parameter at a time
    r = Q('1.04')
    z = Q('.2')
    A = Q('.015')
    h = Q('1.22')
    need(d * z * 7 / 2 < h and cosl(h) > Q('.34'), 'real disk')
    dr, dz, dx = Q('.12'), Q('.016'), Q('.5')
    need((1 + dr * (2 * r + dr)) * (z + dz)**2 / 4 < A, 'complex alpha')
    need(3 / (1 - A * A / 4) < d * d, 'complex d')

    # derivative of sqrt(3)(1-w)^(-1/2) has modulus <1
    dd = Q('.00012')
    need(3 < 4 * (1 - A * A / 4)**3 and 2 * A * A / 4 < dd, 'd shift')
    base = 3 * (Q(1, 6) - (d * z * 7)**2 / 120) / r**2
    delta = d * d * A * A / (24 * Q('.34')**2)
    need(base - delta > Q('.30'), 'decay real')

    # Bound Re integral[(1-b)^2 / (2 D^2)] from below, with
    # D=cos(y)-i*r*sin(y), by separate estimates on five b intervals.
    change = Q('.15')
    y = dd * z * 7 / 2
    need(dr * h + (r + dr) * ex(y) * y < change, 'r perturbation per b')
    y = (d * dz + dd * z) * 7 / 2
    need(r * ex(y) * y < change, 'z perturbation per b')
    need(cosl(h) - change > Q('.19'), 'D real part')
    b0 = Q('.3')
    lo, hi, im = Q('.885'), Q('1.045'), Q('.426')
    need(
        cosl(h * b0) - change * b0 > lo
        and 1 + change * b0 <= hi
        and (r * h + change) * b0 < im,
        'small b real/imaginary'
    )

    def wt(a, b):
        return ((1 - a)**3 - (1 - b)**3) / 6

    mass = wt(0, b0) * (lo**2 - im**2) / (hi**2 + im**2)**2
    for b1 in [Q('.5'), Q('.7'), Q('.85'), Q(1)]:
        # Re[(a+i c)^(-2)] >= -1/(8a^2) for a>0.
        mass -= wt(b0, b1) / (8 * (cosl(h * b1) - change * b1)**2)
        b0 = b1
    need(mass > Q('.0204'), 'real integral')
    perturb = 3 * (A * A / 4) / (1 - A * A / 4)
    keep = 3 * mass - (perturb / 6 + d * d * A * A / 24) / Q('.19')**2
    need(keep > Q('.059'), 'decay on the larger parameter discs')
    need(1 + 7 * ex(7 * dx) / Q('3.14') < 100, 'Cauchy cap with logcaps')
    print('PASS complex parameter discs, integral > .0204, Re K0 <= -.059 t^2')

    # Cauchy in h for series of f'' on |h|=3
    den = cosl(Q('1.5')) * ((1 - r) * ex('1.5') + (1 + r) * em('-1.5')) / 2
    need(den > 0 and 12000 * den**2 > 1, 'Taylor circle')
    need(d * z * 7 < 3 * Q('.81'), 'Taylor ratio')
    ktail = (d * 7)**2 * (Q(1, 6) + A * A / 24) * 12000 * Q('.81')**(M + 1) / Q('.19')
    need(ktail < Q('1e-12'), 'K series')

    # Outer Gauss remainder: fixed complex t distance 0.4
    y = d * z * Q('.4') / 2
    need(r * y * ex(y) < Q('.08'), 'outer D')

    # integral_0^1 sec^2(hb)db <= 1/(h cos h)
    J = 1 / (h * Q('.34')) / (1 - Q('.08') / Q('.34'))**2
    need(d * d * (J / 3 + A * A / 24 * (J + 1 / Q('.26')**2)) < 5, 'K prime')
    need(ex(Q('.4') * (5 * Q('7.4') + Q('10.2'))) < 2 * 10**8, 'outer modulus')
    rem = Q(2 * 10**8, 33 * comb(32, 16)**2) * Q(5, 6)**32

    # factor two allowed for complex quadrature
    need(Q(7, 3) * (2 * rem + 2 * ktail) < Q('1e-10'), 'node analytic error')

    # Cauchy bounds |G^(12)|/12! directly. No second division by 12!.
    fact = prod((Q(1, 2) + j)**2 for j in range(6))
    ratios = [1 / (R * dr), 1 / (Z * dz), 1 / (X * dx)]
    lag = Q('1.69')
    er = sum(100 * fact * ratio**12 * lag**j for j, ratio in enumerate(ratios))
    need(er < Q('5.4e-8'), 'uniform interpolation')
    total = Q('2e-7') + Q('1e-9') + er + lag**3 * (Q('1e-9') + Q('1e-10'))
    need(total < Q('2.603e-7') < Q('1e-6'), 'density budget')
    print(
        'PASS Fourier Taylor series, Gauss rule, Cauchy and interpolation. Density error cap in 1e-12:',
        -(-total * 10**12 // 1)
    )


def tails():
    b = Q('.335')
    t = Q('4.4')
    need(b * b * V > d * d, 'summands')
    need((ex(t * b) - 1 - t * b) / b**2 < Q('16.865'), 'Bennett exponent')
    P = Q('3.3e-12')
    need(2 * ex(Q('16.865') - 44) < P, 'Bennett probability')
    need(sum(Q(j**8, factorial(j)) for j in range(1, 5)) < 4000, 'Z8')
    need(8**4 > 4000 and 8 + 1 + Q(3, 5) < 10, 'W4')

    # He_j absolute monomial sum at 10 bounds its homogeneous rescaling
    # for |x|>=10. Same check at |x0|<=1.734*sqrt(v).
    z = Q('.193')
    hh = [1, 10]
    for j in range(1, 5):
        hh.append(10 * hh[j] + j * hh[j - 1])
    C = [
        1 + 3 * Q(3, 64) * z * z,
        Q('.36') * z**3,
        9 * Q(3, 64) * z * z,
        d / 8 * z + Q('.35') * z**3,
        Q('.136') * z * z,
        Q('.051') * z**3
    ]
    need(
        d / 8 * Q('1.63125') < Q('.36')
        and d / 8 * Q('1.603125') < Q('.35')
        and d / 8 * Q('.2328125') < Q('.051'),
        'coeff'
    )
    need(Q('.0375') + Q('.0984375') < Q('.136') and em(2) > 2 * Q('3.142'), 'constant')
    need(100 + sum(c * y for c, y in zip(C, hh)) < 400, 'polynomial tail')
    a = Q('1.734')
    g = [1, a]
    for j in range(1, 5):
        g.append(a * g[-1] + j * g[-2] / V)
    need(
        a * a / 2 + sum(c * y * z**(2 - j) for j, (c, y) in enumerate(zip(C, g))) < 10,
        'atom polynomial'
    )
    need(56 * V**3 * ex(-V) < Q('.0001'), 'atom')
    need((10 * 128 * 400)**4 * (Q('1.2') * P)**3 < Q('.002')**4, 'Holder tail')

    # decreasing log tail summed over both translated half-lines by integral
    l2 = 2 * ex(-50) * (Q(2500, 1200) + 2500 + 100 + 2)
    need(2 * 128**2 * l2 < Q('.0001')**2, 'tiny masses')
    print('PASS window tail, small mass tail and atom < .004')


def logcaps():
    # Enclose a rectangle around each family of discs. For r and z
    # L has degree at most 3, hence the real part at a+i b is exactly
    # L(a)-b^2 (L(a+1)+L(a-1)-2L(a))/2. For x use Hermite translation.
    caps = [-1e9] * 3
    for i, rad in enumerate(['.12', '.016', '.5']):
        ri = np.arange(-17. if i == 0 else -3., 116. if i == 0 else 104., 2.)[:, None]
        xi = np.arange(-213. if i == 2 else -203., 214. if i == 2 else 204., 2.)[None, :]
        r = interval(ri - 1, ri + 1) / 100
        x = interval(xi - 1, xi + 1) / 20
        h = hermite(x)
        imag2 = interval(0., (I(rad)**2).h)
        for j in (range(33, 108, 2) if i == 1 else range(41, 100, 2)):
            z = interval(float(j - 1), float(j + 1)) / 500
            co = coeff(r, z)
            cent = sum(a * b for a, b in zip(co, h)) - x**2 / 2
            if i < 2:
                plus = coeff(r + 1, z) if i == 0 else coeff(r, z + 1)
                minus = coeff(r - 1, z) if i == 0 else coeff(r, z - 1)
                d2 = sum((a + b - 2 * c) * y for a, b, c, y in zip(plus, minus, co, h))
                cap = cent - imag2 * d2 / 2
            else:
                cap = cent + imag2 * (
                    I(.5) - sum(comb(k, 2) * co[k] * h[k - 2] for k in range(2, 6))
                )
                cap = cap + imag2**2 * sum(comb(k, 4) * co[k] * h[k - 4] for k in range(4, 6))
            need(np.isfinite(cap.h), 'finite complex cap')
            caps[i] = max(caps[i], float(cap.h.max()))
    need(max(caps) < 0, 'reference on complex discs')
    print('PASS upper bounds Re L on r,z,x discs:', caps)


def run():
    start()
    roots()
    high()
    analytic()
    tails()
    logcaps()
    print('PASS analytic budgets')


if __name__ == '__main__':
    run()
