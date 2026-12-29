"""Directed integer certificate for the saddle point proof, Python 3.10+."""

from math import comb, factorial, isqrt
from fractions import Fraction as Q

S = 1 << 80
ORDER = 28
LAST = 64
D = Q(9, 10)
V = 128
N0 = 4 * V


def require(t, message):
    if not t:
        raise ArithmeticError(message)


def raw(l, h):
    x = object.__new__(I)
    x.l, x.h = l, h
    return x


class I:
    __slots__ = ('l', 'h')

    def __init__(self, x=0, y=None):
        if y is None:
            y = x
        self.l = int(Q(x) * S // 1)
        self.h = -int(-Q(y) * S // 1)

    def __add__(x, y):
        if type(y) is not I:
            y = I(y)
        return raw(x.l + y.l, x.h + y.h)

    __radd__ = __add__

    def __neg__(x):
        return raw(-x.h, -x.l)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if type(y) is int:
            if y >= 0:
                return raw(y * x.l, y * x.h)
            return raw(y * x.h, y * x.l)
        if type(y) is not I:
            y = I(y)
        a = x.l * y.l
        b = x.h * y.h
        c = x.l * y.h
        d = x.h * y.l
        return raw(min(a, b, c, d) // S, -(-max(a, b, c, d) // S))

    __rmul__ = __mul__

    def __truediv__(x, y):
        if type(y) is int and y > 0:
            return raw(x.l // y, -(-x.h // y))
        if type(y) is not I:
            y = I(y)
        require(y.l > 0, "positive divisor")
        return x * raw(S * S // y.h, -(-S * S // y.l))

    def __pow__(x, k):
        require(type(k) is int and k >= 0, "exponent")
        if k == 0:
            return one
        if k == 1:
            return x
        z = x**(k // 2)
        a, b = z.l * z.l, z.h * z.h
        w = raw(0 if z.l <= 0 <= z.h else min(a, b) // S, -(-max(a, b) // S))
        return w * x if k % 2 else w

    def mag(x):
        return max(-x.l, x.h)

    def fat(x):
        return raw(-x.mag(), x.mag())

    def __abs__(x):
        return raw(max(0, x.l, -x.h), x.mag())

    def __repr__(x):
        return '[%.8g, %.8g]' % (x.l / S, x.h / S)


zero = I()
one = I(1)


def sqrt_i(x):
    if type(x) is not I:
        x = I(x)
    require(x.l >= 0, "radicand")
    return raw(isqrt(x.l * S), isqrt(x.h * S) + 1)


# Arithmetic with a final remainder interval. Variable h=d/D in [-1,1].
def pad(a):
    return a + [zero] * (ORDER + 1 - len(a))


def strip(a):
    if len(a) <= ORDER + 1:
        return a
    v = sum(x.mag() for x in a[ORDER + 1 :])
    return a[:ORDER] + [a[ORDER] + raw(-v, v)]


def scale(a, c):
    return [x * c for x in a]


def add(*args):
    return [sum(lst, zero) for lst in zip(*(pad(a) for a in args))]


def mul(a, b):
    out = [zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x.l == x.h == 0:
            continue
        for j, y in enumerate(b):
            if y.l != 0 or y.h != 0:
                out[i + j] = out[i + j] + x * y
    return strip(out)


def ev(a, t):
    s = a[-1]
    for x in a[-2::-1]:
        s = s * t + x
    return s


# g_j(r)=f^(j)(0)/j! with f(h)=(log(q+p*exp(h))-p*h)/u.
def cumulant_data():
    a = [Q(1, 2)]
    result = {}
    for j in range(2, LAST + 1):
        # Bound the derivative using Bernstein coefficients on [0,1].
        b = [(i + 1) * a[i + 1] for i in range(len(a) - 1)]
        n = len(b) - 1
        lip = max(
            (
                abs(sum(b[k] * Q(comb(i, k), comb(n, k)) for k in range(i + 1)))
                for i in range(n + 1)
            ),
            default=Q(0)
        )

        # a has denominator dividing j! 2^(j-2).
        den = factorial(j) * 2**(j - 2)
        require(all(den % v.denominator == 0 for v in a), 'integral cumulants')
        result[j] = ([int(v * den) for v in a], den, I(lip))
        c = [Q(0)] * (len(a) + 1)
        for i, x in enumerate(a):
            c[i + 1] += (i + 2) * x / (2 * (j + 1))
            if i:
                c[i - 1] -= i * x / (2 * (j + 1))
        a = c
    return result


def cumulants(r):
    v = {}
    h = (r.l + r.h) // 2
    for j, (a, den, lip) in CG.items():
        # fixed-point Horner at the midpoint, with outward rounding
        t = raw(h, h)
        val = I(a[-1])
        for x in a[-2::-1]:
            val = val * t + x
        v[j] = val / den + (lip * raw(-r.h + h, r.h - h))
    return v


def data():
    global CG, M, root_tau, delta, err, mon
    CG = cumulant_data()
    dmax = sqrt_i(I(3) / (one - one / (4 * N0 * N0)))
    root_tau = raw(sqrt_i(3).l, dmax.h) / 2
    M = {}
    for j in range(2, LAST + 1):
        lo = sqrt_i(3)**j * (one / (j + 1) - I(j * (j - 1)) / (24 * N0 * N0))
        hi = dmax**j / (j + 1)
        M[j] = raw(lo.l, hi.h)
    M[2] = one
    delta = I(D)

    # Radius 2.8 for the second derivative, normalized by u.
    rho = I('1.733') * delta / I('2.8')
    require(rho.h < I('.558').l, 'radius ratio')

    # Each tail of k, k', ..., k'''' has degree j-a in h.
    err = {}
    for a in range(5):
        j = LAST + 1
        t = (
            I(2560) * rho**(j - 2) * delta**(max(0, 2 - a))
            * I(j)**max(0, a - 2)
            / delta**max(0, a - 2)
        )
        err[a] = (3 * t).fat()  # successive ratio < 2/3
    mon = moment_bounds()


def k_functions(g):
    rows = []
    for a in range(5):
        t = [zero] * (LAST + 1 - a)
        for j in range(max(a, 2), LAST + 1):
            t[j - a] = g[j] * M[j] * (factorial(j) // factorial(j - a)) * delta**(j - a)
        t = strip(t)
        t[-1] = t[-1] + err[a]
        rows.append(t)
    return rows


def polynomials(g, moments=None):
    """Use the same coefficient formulas for interval and formal evaluation."""
    if moments is None:
        moments = M
    a, b, c, d = [g[k] * factorial(k) * moments[k] for k in range(3, 7)]
    zero = 0 * a
    one = zero + 1
    P = [
        zero,
        zero,
        zero,
        a / 6,
        (b - 3 * a**2) / 24,
        (c - 10 * a * b + 15 * a**3) / 120,
        (d - 15 * a * c - 10 * b**2 + 105 * a**2 * b - 105 * a**4) / 720
    ]
    dd = [one] + [-(k + 1) * (k + 2) * P[k + 2] for k in range(1, 5)]
    B = [zero]
    for k in range(1, 5):
        B.append(
            dd[k] / 2 - sum(i * B[i] * dd[k - i] for i in range(1, k)) / k
            if k > 1
            else dd[k] / 2
        )
    R0 = b / 8 - 5 * a * a / 24
    R1 = (c - 2 * a * b) / 8 - 5 * (2 * a * b - 3 * a**3) / 24
    R2 = (
        (d / 2 - 2 * a * c + b * (3 * a * a - b)) / 8
        - 5 * (b * b + a * c - 6 * a * a * b + a * a * (6 * a * a - 3 * b / 2)) / 24
        - a * R1 / 2
    )
    return P, B, [R0, R1, R2]


def cancels(t, k):
    # Sanity check only. Exact symbolic divisibility is checked in
    # certificate/algebra.py. Interval containment alone is not equality.
    require(all(x.l <= 0 <= x.h for x in t[:k]), 'vanishing check')
    return t[k:]


def residuals(func, PB):
    k, z, J, T, U = func
    P, B, R = PB
    zs = [[one], z]
    for i in range(2, 7):
        zs.append(mul(z, zs[-1]))

    # z^2/2 - dz + k - P(z)
    a = cancels(
        add(
            scale(zs[2], Q(1, 2)),
            scale(strip([zero] + z), -delta),
            k,
            *(scale(zs[i], -P[i]) for i in range(3, 7))
        ),
        7
    )

    # derivative of -.5 log J-B(z) times 2J
    J2 = mul(J, J)
    f = add(*(scale(zs[i - 1], -2 * i * B[i]) for i in range(1, 5)))
    b = cancels(add(scale(T, -1), mul(J2, f)), 4)

    # J^3 times 24(C-R(z))
    f = add(*(scale(zs[i], -24 * R[i]) for i in range(3)))
    c = cancels(add(scale(mul(J, U), 3), scale(mul(T, T), -5), mul(mul(J2, J), f)), 3)
    return a, b, c


def moment_bounds():
    # upper moments using normalized cumulants in r cells
    cap = [0] * 15
    for i in range(64):
        g = cumulants(I(Q(i, 64), Q(i + 1, 64)))
        for j in range(2, 15):
            cap[j] = max(cap[j], (abs(g[j]) * factorial(j) * M[j]).h)
    coeff = [raw(0, c) / (sqrt_i(V)**max(0, j - 2)) for j, c in enumerate(cap)]
    mm = [one, zero]
    for i in range(2, 15):
        mm.append(sum(comb(i - 1, j - 1) * coeff[j] * mm[i - j] for j in range(2, i + 1)))
    return mm


# A jet (value, D, T), products have the cross term 2D*D.
# Entry (a,b) represents a+b/v for all v>=V.
def jet_prod(x, y):
    a, b, c = x
    A, B, C = y
    return a * A, a * B + b * A, a * C + c * A + 2 * b * B


class Split:
    def __init__(self, a, b=zero):
        self.a = a
        self.b = b

    def __add__(self, y):
        return Split(self.a + y.a, self.b + y.b)

    def __mul__(self, y):
        if type(y) is not Split:
            return Split(self.a * y, self.b * y)
        return Split(
            self.a * y.a, self.a * y.b + self.b * y.a + (self.b * y.b) * I(0, Q(1, V))
        )

    __rmul__ = __mul__

    def val(self):
        return self.a + self.b * I(0, Q(1, V))


def principal(g, PB, r):
    P, B, R = PB
    jets = [[Split(one), Split(zero), Split(zero)]]
    kap = [None, [Split(zero), Split(root_tau), Split(zero)]]
    h = I(0, Q(1, V))
    for j in range(2, 7):
        c, d, e = [g[k] * factorial(k) * M[j] for k in range(j, j + 3)]
        kap.append([Split(zero, t * (h**(j - 2))) for t in (c, d, e - r * d)])
    val = (one - r**2) / 4
    for i in range(1, 7):
        m = [Split(zero) for k in range(3)]
        for j in range(1, i + 1):
            y = jet_prod(jets[i - j], kap[j])
            m = [x + z * comb(i - 1, j - 1) for x, z in zip(m, y)]
        jets.append(m)
        t = m[2]
        if i >= 3:
            require(t.a.mag() == 0, 'zero constant')
            val = val + t.b * P[i]
        if i < len(B):
            val = val + t.val() * B[i]
        if i < len(R):
            val = val + h * t.val() * R[i]
    return val


def exp_minus(t):
    # upper bound on exp(-t), t nonnegative
    require(t.l >= 0, "nonnegative exponent")
    x = raw(t.l, t.l)
    v = one
    for j in range(64, 0, -1):
        v = one + x * v / j
    return one / v


def absbox(t, pol):
    mid = (t.l + t.h) // 2
    h = pol[-1].h
    l = pol[-1].l
    a = b = 0
    for i in range(len(pol) - 2, -1, -1):
        j = i + 1

        # Enclose derivative by interval Horner
        u, v, w, x = a * t.l, a * t.h, b * t.l, b * t.h
        a = min(u, v, w, x) // S + pol[j].l * j
        b = -(-max(u, v, w, x) // S) + pol[j].h * j
        l, h = (
            min(l * mid, h * mid) // S + pol[i].l, -(-max(l * mid, h * mid) // S) + pol[i].h
        )
    return max(-l, h) + ((t.h - mid) * max(-a, b) + S - 1) // S


def at(r):
    g = cumulants(r)
    f = k_functions(g)
    P = polynomials(g)
    return f, residuals(f, P), principal(g, P, r), P


def norm_cap(limits, index, m):
    # Upper bound on sum of C_i^2 E[X^(2m)1_i] by greedy allocation.
    budget = mon[2 * m].h
    ans = 0
    for row in sorted(limits, key=lambda rec: -rec[index]):
        cost = row[index]
        mass = min(budget, row[index + 3])
        ans += mass * cost**2
        budget -= mass
    return sqrt_i(raw(0, (ans + S * S - 1) // (S * S)))


def group(left, right, mesh=80, steps=48, div=64):
    span = right - left
    boxes = [I(Q(k, steps), Q(k + 1, steps)) * s for s in [1, -1] for k in range(steps)]
    amp = one / (one - I(3 * (ORDER + 1)**2) / (2 * mesh**2))
    caps = [[0] * 3 for t in boxes]
    for j in range(mesh + 1):
        w = Q(j, mesh)
        f, res, _, _ = at(I(left + span * w * w * (3 - 2 * w)))
        if j == 0:
            flo = f
        if j == mesh:
            fhi = f
        for t, m in zip(boxes, caps):
            for a in range(3):
                m[a] = max(m[a], absbox(t, res[a][:-1]))
    tail = [0] * 3
    low = 10 * S
    for j in range(div):
        f, res, base, pol = at(I(left + span * j / div, left + span * (j + 1) / div))
        low = min(low, base.l)
        for i, x in enumerate(res):
            tail[i] = max(tail[i], x[-1].mag())
        w = (
            sum(abs(x) for x in pol[0])
            + sum(abs(x) for x in pol[1]) / V
            + sum(abs(x) for x in pol[2]) / V**2
        )
        require(w.h <= I('.70').l, 'outside polynomial')
    inv = one
    limits = []
    for j, (t, m) in enumerate(zip(boxes, caps)):
        if j % steps == 0:
            mb = 0
            peak = S
        sign = 1 if j < steps else -1
        lo, hi = (flo, fhi) if sign == 1 else (fhi, flo)
        k, z, J, T, U = lo
        jac = ev(J, t)
        zh = ev(z[1:], t)
        v1, v2, v3 = [
            raw(0, c) * amp + raw(0, b) * abs(t)**(ORDER - l)
            for c, b, l in zip(m, tail, (7, 4, 3))
        ]
        mb = max(mb, (v2 / (jac * 2)).h)
        out = [v1 / zh**7, delta * raw(0, mb) / (5 * zh**5), v3 / (24 * jac**3 * zh**3)]

        # rate at the endpoint closest to zero, maximal |z| at the far endpoint
        t0 = I(sign * Q(j % steps, steps))
        t1 = I(sign * Q(j % steps + 1, steps))
        zmax = abs(ev(hi[1], t1))
        rate = t0 * delta * ev(z, t0) - ev(k, t0)
        require(rate.l >= 0, 'rate')
        prob = exp_minus(rate * V)
        next_peak = max(peak, (one / (jac**4)).h)
        inv = inv + prob * raw(0, next_peak - peak)
        peak = next_peak

        # v^m exp(-v*rate) decreases if V*rate >= m.
        cap = [
            (prob * (zmax**(2 * a)) * V**a).h if V * rate.l >= a * S else mon[2 * a].h
            for a in [7, 5, 3]
        ]
        limits.append([x.h for x in out] + cap)
    norm = sum(norm_cap(limits, j, m) for j, m in enumerate([7, 5, 3])) / (sqrt_i(V)**3)
    Jerr = sqrt_i(inv) * I('1.18') * 9 / V
    gap = raw(low, low) - I('1.415') * (norm + Jerr) - I('.011')
    require(gap.l > I(".060").h, ("gap", left, right, gap))
    return low, norm.h, sqrt_i(inv).h, Jerr.h, gap.l


def below(i, b, note):
    require(i.h < I(b).l, (note, i, b))


def scalar(N=128):
    # single-Bernoulli characteristic function at |y|<=1.5
    cells = []
    for j in range(N):
        t = I(Q(9 * j, 4 * N), Q(9 * (j + 1), 4 * N))
        a = I(Q(1, 2)) - t / 24 + t**2 / 720 - t**3 / 40320 + I(0, 1) * t**4 / 3628800
        b = I(Q(1, 24)) - t / 720 + t**2 / 40320 - I(0, 1) * t**3 / 3628800
        c = I(Q(1, 720)) - t / 40320 + I(0, 1) * t**2 / 3628800
        cells.append((t, a, b, c))
    coeff = [I(Q(1, k + 3)) for k in range(12)]
    for j in range(N):
        u = I(Q(j, 4 * N), Q(j + 1, 4 * N))
        r = sqrt_i(one - 4 * u)
        for t, a, b, c in cells:
            z = 2 * u * a * t
            l = ev(coeff, z) + I(0, 1) * z**12 / (15 * (one - z))
            L = -c + u * b * (I('.5') + a) - 4 * u**2 * a**3 * l
            below(abs(L), '.0025', 'real remainder')
            below(-(I(Q(1, 24)) - u / 4 + t * L), '.0265', 'negative part')
            below(abs(r * (b - u * a) / (one - z)), '.05', 'phase')
    print('PASS scalar Taylor bounds:', N * N, 'rectangles', flush=True)


def exp_l(x, n=110):
    y = Q(1)
    for i in range(n, 0, -1):
        y = 1 + y * x / i
    return y


def exp_u(x, n=90):
    require(0 <= x < n + 2, 'exponential argument')
    return exp_l(x, n) + x**(n + 1) / factorial(n + 1) / (1 - x / (n + 2))


def analytic():
    # coefficient and tilt data
    require(Q('1.733')**2 * (Q(4, 3) - Q(1, 3 * N0**2)) > 4, 'weights')
    require(Q('1.733')**3 / 4 < Q('1.302'), 'M3')
    co = sum((-1)**j * Q('1.4')**(2 * j) / factorial(2 * j) for j in range(6))
    require(co > 0 and exp_u(Q('2.8')) < 640 * co**2, 'Cauchy')
    require(Q('.558') * Q(66, 65)**2 < Q(2, 3), 'series ratio')
    require(exp_u(Q('1.56')) < Q('4.8'), 'tilt factor')
    require(exp_u(Q('1.302') * D) * Q('.307') < 1, 'lower variance')
    require(Q(3, V) < Q('.307') * Q('.077'), 'H')
    c = Q('1.302')
    require((1 - (1 + c * D) / exp_l(c * D)) / c**2 > Q('.19'), 'tail rate')
    b = Q('1.733')
    require(
        D * D / 2 + c / b * ((exp_u(b * D) - 1 - b * D) / b**2 - D * D / 2) < Q('.71'),
        'mgf cutoff'
    )

    # Signed real-part integration.
    t = Q(13, 16)
    root = sqrt_i(t)
    error = I('.0025') * 15 + I('.01') * 105 / 6 + I(105) / (1152 * I(t**4) * root)
    positive = error + I('.0265') * 945 / 72 + I(10395) / 31104
    negative = error + I(945) / 1728
    below(positive, '1.13', 'positive')
    below(negative, '1', 'negative')

    # Two small frequency tails, normalized by H^2.
    h = Q('.077')
    require((1 - Q('1.125')**2 / 6)**2 > Q('.57'), 'sinc')
    require(4 / Q('3.142')**2 > Q('.4'), 'sinc pi')
    a = Q('1.5')**2 / h
    b = Q('2.25')**2 / h

    def tail(c, a, lo):
        require(lo**2 < a, 'frequency lower limit')
        return Q('.8') / (lo * c * exp_l(c * a / 2))

    freq = tail(Q('.57'), a, Q('5.4')) + tail(Q('.4'), b, Q('8.1'))
    gauss = tail(Q(1), a, Q('5.4')) * (1 + h * (a**2 / 24 + a**3 / 72) / (1 - 7 / a))
    require(freq + gauss < Q('.013') * h * h, 'low frequency tails')

    # Complementary frequencies, 2 sum sin^2/n weighted by tilted variances.
    require(Q('1.57') - Q('1.571')**3 / (6 * N0**2) > Q(1, 1) / Q('.64'), 'sine sum')
    require(
        (1 / exp_u(Q('1.56') * Q('.32')) - 1 / exp_l(Q('1.56'))) / Q('1.56')
        - Q(1, N0) > Q('.25'),
        'decay'
    )
    require(Q(12 * 12) > V and Q('1.155')**2 > Q(4, 3), 'sigma')
    common = Q('2.51') * Q('2.6') * 12 * V * (Q('4.8') * V / 3)**2
    require(common * 102 / exp_l(Q(V, 4)) < Q('.001'), 'ordinary high frequency')

    # p < 0.01. In the negative-tilt case J <= 1, odds <= 1.02p.
    small = Q('2.51') * Q('1.16') * 12 * Q(6) * V**2 * Q(V, 3)**2
    require(small / exp_l(Q(V, 4)) < Q('.001'), 'negative tilt high frequency')
    require(
        common * 200 * V / exp_l(Q('.68') * V) < Q('.001'), 'positive tilt high frequency'
    )

    # |log(1+x)-x|. Upper and lower estimates for x-kappa.
    lam = Q(1, 3) + Q('1.15') * h
    require(Q('1.02') + lam**2 / (2 * (1 - h * lam)) < Q('1.18'), 'log')

    # Tail errors, after removing the s=0 atom.
    m8 = sum(Q(j**8, factorial(j)) for j in range(1, 5))
    require(m8 < 4000 and Q('8')**4 > m8 and V * V > m8, 'Z8')
    require(Q(8, 1) / (D * V - 7) < Q('.1'), 'eighth moment tail')
    require(
        (25 * V**2)**4 * (Q('2.2') / exp_l(Q('.19') * V))**3 < Q('.009')**4, 'weighted tail'
    )
    require(12 * V**5 / exp_l(Q(V, 2)) < Q('.0002')**2, 'very small masses')
    require(4 * (4 + Q('1.2') * Q('1.734')**6) < 160, 'atom coefficient')
    require(160 * V**3 / exp_l(Q(V)) < Q('.0001'), 's=0')
    print('PASS analytic constants, frequency and mass tails.', flush=True)


def run():
    require(V == 128 and D == Q('.90') and LAST == 64 and ORDER == 28, 'parameters')
    analytic()
    scalar()
    data()
    print(
        'PASS moment bounds E[X^6], E[X^10], E[X^14] <=',
        [(mon[j].h + S - 1) // S for j in (6, 10, 14)],
        flush=True
    )
    print('Rows give lower/upper bounds in units 1/1000000, rounded outward.')
    print('r-left r-right    base-lo smooth-hi inv-hi log-hi F-lo')
    for a, b in [(0, 4), (4, 8), (8, 12), (12, 14), (14, 15), (15, 16)]:
        left, right = Q(a, 16), Q(b, 16)
        bounds = group(left, right)
        row = [
            (x * 1000000 + (0 if i in [0, 4] else S - 1)) // S for i, x in enumerate(bounds)
        ]
        print(str(left), str(right), '  ', *row, flush=True)
    print('PASS: -p^2(1-p)^2 H_n^(2) > 0.060 when np(1-p) >= 128.')


if __name__ == '__main__':
    run()
