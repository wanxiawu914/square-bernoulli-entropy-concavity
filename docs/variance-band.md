# The variance band from 26.9 to 128

**Claim.** For $n\ge 201$, $0<p\le 1/2$ and $26.9\le v=np(1-p)\le 128$,

$$
F=-p^2(1-p)^2 H_n''(p)>0.07056.
$$

Here $H_n$ is the entropy in nats of $S=\sum_{j=1}^n(2j-1)B_j$ for independent
Bernoulli variables with success probability $p$. This range meets the
[low-intensity estimate](low-intensity.md) since $np\ge 32$ implies
$v\ge 32(1-32/201)>26.9$. It meets the [large-variance estimate](large-variance.md)
at $v=128$.

The proof uses a polynomial approximation to the log mass. Its contribution
to $F$ follows from five moments. Fourier inversion bounds the remaining
error uniformly in $n$, and interpolation extends the numerical bounds from
a finite grid to continuous parameters. The zero atom and both tails are
treated separately.

## III.1. A one-sided bound for the logarithmic error

Put $q=1-p$, $u=pq$, $r=1-2p$, $\lambda=np$, $z=v^{-1/2}$ and $P_s=\Pr(S=s)$.
Write

$$
\begin{aligned}
K&=\sum_j B_j, & Z&=K-\lambda, & W&=Z^2-rZ-v,\\
m^2&=(4n^2-1)/3, & \sigma&=m\sqrt v, & \tau&=n^2/m^2,\\
x_s&=(s-n^2p)/\sigma, & X&=x_S, & Y_s&=\sigma P_s.
\end{aligned}
$$

The [curvature identity](finite-and-sparse.md) and projection of $Z$ on $X$ give

$$
F=\mathbb E[W\log Y_S]+\mathbb E[(\mathbb E[Z\mid S])^2]
\ge \mathbb E[W\log Y_S]+\tau v.
$$

Indeed $\mathbb EW=0$, $\mathbb E X^2=1$ and $\mathbb E[ZX]=\sqrt{\tau v}$.
Also $W\ge-v-1/4$ by completing the square. The expansion
$W=2\sum_{i<j}(B_i-p)(B_j-p)$ gives $\mathbb E W^2=2n(n-1)u^2\le 2v^2$.

Choose a real polynomial $L$ and set $R_s=\log Y_s-L(x_s)$ on the support.
Use $t_+=\max(t,0)$ and $t_-=\max(-t,0)$. For any event $E$,

$$
\mathbb E[W R_S\mathbf 1_E]\ge
-(v+1/4)\mathbb E[(R_S)_+\mathbf 1_E]
-\sqrt 2\,v\sqrt{\mathbb E[(R_S)_-^2\mathbf 1_E]}.
\tag{III.1}
$$

This split only charges the first moment of the positive error. To apply
it, let $a=e^{L(x_s)}$, $y=Y_s$ and suppose $-e_-\le y-a\le e_+$ with
$e_\pm\ge 0$. Then

$$
\begin{aligned}
y(\log(y/a))_+&\le e_+[1+\log(1+e_+/a)],\\
y(\log(y/a))_-^2&\le \min(4a/e^2,e_-^2/a).
\end{aligned}
\tag{III.2}
$$

The first inequality uses $\log(1+t)\le t$ on the part multiplied by $a$.
The second uses $\max_{0\le t\le1}t\log^2 t=4/e^2$ and
$\sqrt t\,|\log t|\le 1-t$ on that interval. Both left sides are zero by
continuity at $y=0$. Thus absolute errors on the density suffice even when
a cell contains very small probabilities.

## III.2. The polynomial and its exact contribution

Use the probabilists' Hermite polynomials defined by
$\exp(tx-t^2/2)=\sum_{j\ge 0}\mathrm{He}_j(x)t^j/j!$. Set

$$
\begin{aligned}
B&=\sqrt 3\,r/8, & C&=0.1125r^2-0.0375, & D&=\sqrt 3\,r(3r^2-2)/80,\\
J_5&=(D-12BC+27B^3)/2, &
J_3&=(126B^3-36BC)/2, &
J_1&=(108B^3-24BC)/2 .
\end{aligned}
$$

We use

$$
\begin{aligned}
L(x)={}&-\tfrac12\log(2\pi)-x^2/2+Bz\mathrm{He}_3(x)\\
&+z^2[(C-4.5B^2)\mathrm{He}_4(x)-9B^2\mathrm{He}_2(x)-3B^2]\\
&+z^3[J_5\mathrm{He}_5(x)+J_3\mathrm{He}_3(x)+J_1\mathrm{He}_1(x)] .
\end{aligned}
\tag{III.3}
$$

This is a choice of reference function. All estimates below bound its
actual error, so the argument requires no asymptotic expansion.

Write $M_j=n^{-1}\sum_{i=1}^n((2i-1)/m)^j$,
$T_j=\mathbb E[W\mathrm{He}_j(X)]$ and $a_0=\sqrt{\tau v}$.
For a direct derivation, put $h_i=(2i-1)/\sigma$ and
$\rho_i(t)=pe^{t h_i}/(q+pe^{t h_i})-p$. Independence gives

$$
\sum_{j\ge 0} T_j t^j/j!
=\mathbb E[e^{tX-t^2/2}]\sum_{i\ne k}\rho_i(t)\rho_k(t).
$$

For $w=t h_i$, the expansion of $\rho_i(t)/u$ through degree four is
$w+rw^2/2+(1-6u)w^3/6+r(1-12u)w^4/24$.
The first factor is $1+rM_3zt^3/6+O(t^4)$. Collecting coefficients gives

$$
\begin{aligned}
T_1&=0, & T_2&=2a_0^2-2u,\\
T_3&=6a_0r-6urM_3z,\\
T_4&=8\sqrt\tau M_3(1-6u)+6r^2+(-14+72u)M_4/n,\\
T_5&=10rM_3zT_2+20r(1-6u)M_3z\\
&\quad+10a_0r(1-12u)M_4z^2+ur(-30+240u)M_5z^3 .
\end{aligned}
$$

In this range $0.866<\sqrt\tau<0.867$ and $2\tau<1.501$, since
$\tau=3/(4-1/n^2)\ge 3/4$. Put $d=2n/m$, so $1.732<d<1.733$.
Convexity and the midpoint rule on $[0,1]$ give $M_j\le d^j/(j+1)$ for
$j\ge1$. The odd-cube sum gives $M_3=(2-1/n^2)(n/m)^3$.
Hence $1.29<M_3<1.302$, $M_4<1.81$ and $M_5<3$. In particular $T_5\ge0$,
since the expression after factoring out $rz$ is at least

$$
10(1.29)(1.5v-0.5)-10(1.302)-20(0.867)(1.81)-7.5(3)/v>0.
$$

All $J_j$ are nonnegative for $0\le r\le1$, as is $T_3$.
The quadratic term in $L$ reduces $\tau v$ to $u$.
In the remaining terms, $BzT_3-9B^2z^2T_2\ge0.47r^2$ and
$C-4.5B^2=-0.0375-0.0984375r^2$. The formula for $T_4$ now yields

$$
\begin{aligned}
\tau v+\mathbb E[W L(X)]\ \ge\ &
u+0.47r^2\\
&-(0.0375+0.09844r^2)\,[9.04(1-6u)_++6r^2+0.04]z^2 .
\end{aligned}
\tag{III.4}
$$

The scalar bounds are checked in [bounds.py](../certificate/bounds.py).

## III.3. Fourier inversion with a length-independent error

For $s>0$ and $|x_s|\le10$, we will enclose $Y_s-e^{L(x_s)}$.
Put $\alpha=uz^2=1/n$, so $d=\sqrt{3/(1-\alpha^2/4)}$. For the
characteristic function $\phi(t)=\mathbb E e^{itX}$, lattice inversion gives

$$
Y_s=\frac1{2\pi}\int_{-\pi\sigma}^{\pi\sigma}\phi(t)e^{-itx_s}\,dt .
$$

### III.3.1. Frequencies above 7

Set $\theta=t/\sigma$. The product of the Bernoulli factors and the sum of
the odd cosines give

$$
|\phi(t)|\le \exp\left[-v\left(1-\frac{\sin(2n\theta)}{2n\sin\theta}\right)\right].
\tag{III.5}
$$

At $\theta=0,\pi$ the quotient has limiting values $1,-1$, respectively.
Use the positive half-axis with normalization $1/\pi$. For
$7\le t\le\pi\sigma/(2n)$ the exponent is at most $-18.45$. Indeed,
$\theta/\sin\theta<1.00002$ and
$v[1-\operatorname{sinc}(1.732\cdot7/\sqrt v)]$ increases with $v$.
For the latter fact, integrate $1-\cos y$ using
$\operatorname{sinc} x=\int_0^1\cos(bx)\,db$ and use the decrease of
$(1-\cos y)/y^2$ on $[0,\pi]$.

For the remaining frequencies let $b=2n\min(\theta,\pi-\theta)$.
Near $\pi$ the ratio in (III.5) is nonpositive when $b<\pi$.
For $\pi\le b\le8$ it is bounded above by $0.23$, using
$|\operatorname{sinc} b|<0.225$ and $(b/2n)/\sin(b/2n)<1.002$.
The sinc estimate follows from $|\sin b|\le1$ beyond $1/0.225$ and the
tangent to $\sin(b-\pi)$ at $b-\pi=1.35$ before that point.
For $8\le b\le40$ use $1.002/b\le0.13$, and for $b\ge40$ use
$\pi/(2b)<0.04$. Combining both edges up to $b=40$ costs at most

$$
1.155\cdot6 e^{-18.45}
+\frac{1.155\sqrt v}{\pi}(8e^{-0.77v}+32e^{-0.87v})<10^{-7}.
$$

Here $\sigma/n<1.155\sqrt v$ and $\sqrt v<12$.
On $b\ge40$, when $p\ge0.02$ we obtain directly

$$
\sigma e^{-0.96v}\le 1.155v^{3/2}e^{-0.96v}/0.0196<5.1\cdot10^{-8}.
$$

For $p<0.02$ the factor $\sigma$ can be arbitrarily large.
Put $h=p/q$ and $A(\theta)=\sum_j\log(1+h e^{i(2j-1)\theta})$, using
the convergent power series. The uncentered characteristic function is
$q^n e^A$. Subtract $q^n(1+A)$ on $b\ge40$. Taylor's integral remainder
has modulus at most $e^{-0.96v}|A|^2/2$ because both $q^n$ and $q^n|e^A|$
are at most $e^{-0.96v}$ there. With normalized circle measure, orthogonality
at each power of $h$ gives

$$
\|A\|_2\le \sqrt n[-\log(1-h)]\le1.05\sqrt n\,p .
$$

For $s>0$ the $s$th Fourier coefficient of $q^n(1+A)$ on the whole
circle is bounded by $1.05p q^n$, since each power of $h$ has at most
one index contributing to that frequency. Subtract the contribution on
$b<40$, of normalized measure $40/(\pi n)$, using $|A|\le1.05np$.
The resulting bound is

$$
\tfrac12\sigma e^{-0.96v}n(1.05p)^2+
1.05\sigma p e^{-v}+\frac{40\sigma}{\pi n}e^{-v}(1+1.05np)
<5.1\cdot10^{-8}.
$$

For the last comparison use $np=v/q\le v/0.98$ and the decrease of each
exponential times its power of $v$ for $v\ge26.9$. Thus a uniform charge
of $2\cdot10^{-7}$ covers all omitted frequencies. The restriction $s>0$
was essential in the Fourier coefficient estimate.

### III.3.2. Replacing the finite sum on the central frequencies

For $|t|\le7$ let $\mathcal K(t)=\log\phi(t)$ be the continuous branch
through zero. Write $f(h)=(\log(q+pe^h)-ph)/u$. Then $f(0)=f'(0)=0$ and

$$
f''(h)=(\cosh(h/2)-r\sinh(h/2))^{-2}.
$$

The exact $\mathcal K(t)$ equals $z^{-2}$ times the average of $f(idztb)$
over the $n$ midpoints in $[0,1]$. Replace this average by the integral
minus $\alpha^2/24$ times the change of the first derivative with respect
to $b$ between the endpoints. Integrating twice gives

$$
\mathcal K_0(t)=-d^2t^2\int_0^1
\frac{(1-b)^2/2-\alpha^2/24}
     {(\cos(dztb/2)-ir\sin(dztb/2))^2}\,db .
\tag{III.6}
$$

Taylor expansion in each cell gives the error constant $1/1920$ for
the fourth-order term. Replacing the mean of the midpoint second
derivatives by the integral of the second derivative adds $1/24^2$.
Consequently

$$
|\mathcal K-\mathcal K_0|
\le(1/1920+1/576)\alpha^4d^4z^2t^4\sup|f^{(4)}|
\le1.1\cdot10^{-10}t^4 .
$$

Here $|dzt/2|<1.18$ and direct differentiation bounds $|f^{(4)}|$ by
$1.5/\cos^4(1.18)+0.5/\cos^2(1.18)<200$.
The inequality $1-\cos y\ge y^2/2-y^4/24$ in the product bound (III.5)
gives $\Re\mathcal K\le-[1/2-1.81(7\cdot0.193)^2/24]t^2$.
Thus both real parts are at most $-0.30t^2$. Since
$\pi^{-1}\int_0^\infty t^4e^{-0.30t^2}\,dt<5$, replacing the exponent
costs less than $10^{-9}$ after inversion.

It remains to enclose the function of three continuous variables

$$
G(r,z,x)=\frac1{2\pi}\int_{-7}^{7}e^{\mathcal K_0(t)-itx}\,dt-e^{L(x)} .
\tag{III.7}
$$

Equations (III.6) and (III.7) extend over the grid below, including $r=1$ where
the expression for $f$ has a removable singularity.

## III.4. Continuous coverage by twelve-point interpolation

[band.py](../certificate/band.py) uses the following uniform grids.
The outer five points at each end supply the extended interpolation stencils.

| Variable | Covered interval | Step | All node indices in units of the step |
| --- | --- | --- | --- |
| $r$ | $[0,1]$ | $1/128$ | $-5,\ldots,133$ |
| $z$ | $[90/1024,198/1024]$ | $1/1024$ | $85,\ldots,203$ |
| $x$ | $[-10,10]$ | $1/32$ | $-325,\ldots,325$ |

The endpoints in $z$ cover the full range of $v^{-1/2}$.
The tensor grid has $139\cdot119\cdot651=10{,}768{,}191$ nodes.
Each cell uses the twelve neighboring indices $-5,\ldots,6$ relative
to its left endpoint in each coordinate.

### III.4.1. Bounding the interpolant on the whole cell

On a cell rescaled to $[0,1]$, let $P$ denote interpolation on these twelve
nodes and let $B_{i,11}$ be the Bernstein basis. If $\ell_j$ is a Lagrange
basis polynomial, write $\ell_j=\sum_i b_{ij}B_{i,11}$.
Nonnegativity and the partition of unity imply

$$
\|P\|_\infty\le\max_i\sum_j|b_{ij}|=\frac{467629}{277200}<1.69 .
$$

The function `lagrange` computes this bound over the rationals using
the Bernstein coefficient $\binom{i}{k}/\binom{11}{k}$ of the monomial
$t^k$ at index $i$.

For tighter range bounds let $\ell$ denote linear interpolation on the
central endpoints and $h_j(t)=(t-j)_+$. Any data sequence on the stencil
is an affine sequence plus a linear combination of $h_j$, with
coefficients equal to its centered second differences $\Delta^2 f_j$.
Therefore

$$
P f(t)-\ell f(t)=\sum_{j=-4}^5\Delta^2 f_j\,[P h_j(t)-\ell h_j(t)].
$$

The largest absolute Bernstein coefficient of each bracket bounds its
magnitude on the entire cell. The function `polybox` starts with the hull of the
central values and enlarges it by these bounds times the magnitudes of
the corresponding second differences. Applying this separately along
each axis encloses the whole tensor interpolant.

### III.4.2. Analyticity and a uniform bound on complex discs

The real points between the extreme nodes lie in

$$
-0.04\le r\le1.04,\qquad 0.08\le z\le0.20,\qquad |x|\le10.2 .
$$

Complexify one coordinate at a time about any such real point, with radii
$R_r=0.12$, $R_z=0.016$ and $R_x=0.5$. We show that each resulting disc
has $|G|<100$.

**The denominator in (III.6).** For the $r$ and $z$ discs use
$\alpha=(1-r^2)z^2/4$ and continue the positive branch of $d$.
The bounds

$$
|\alpha|\le[1+0.12(2\cdot1.04+0.12)]\,(0.20+0.016)^2/4<0.015,
\qquad |d|<1.733
$$

follow directly. The derivative of $\sqrt3(1-w)^{-1/2}$ has magnitude
below 1 for $|w|\le0.015^2/4$. Hence $d$ changes from its real center by
less than $0.00012$. Write $y=dztb/2$, $D_y=\cos y-ir\sin y$, and use a
subscript $0$ for the real center. We have $|y_0|\le1.22b$.

When $r$ varies, first change $r$ at $y_0$ and then change $y$ by at
most $\eta b$, with $\eta=0.00012\cdot0.20\cdot7/2$. Writing
$D_y=((1-r)e^{iy}+(1+r)e^{-iy})/2$ gives

$$
|\partial_y D_y|\le e^{|\Im y|}\frac{|1-r|+|1+r|}{2},\qquad
\frac{|1-r|+|1+r|}{2}\le\max(1,|r_0|)+|r-r_0|\le1.16 .
$$

The second inequality uses the real center $r_0$. Hence

$$
|D_y-D_0|\le(0.12\cdot1.22+1.16e^\eta\eta)b\le0.15b .
$$

When $z$ varies, take $\eta=(1.733\cdot0.016+0.00012\cdot0.20)7/2$ and
use $|D_y-D_0|\le1.04 e^\eta\eta b\le0.15b$ since $r=r_0$.
Thus $a=\Re D_y\ge\cos(1.22b)-0.15b>0.19$ throughout the discs.

**Decay of the integrand.** Put $c=\Im D_y$ and
$A=\int_0^1(1-b)^2D_y^{-2}\,db/2$. For $0\le b\le0.3$,
$0.885\le a\le1.045$ and $|c|\le0.426$. Elsewhere apply
$\Re(a+ic)^{-2}\ge-1/(8a^2)$, which follows from $(c^2-3a^2)^2\ge0$.
Take the successive endpoints $b_i=0,0.3,0.5,0.7,0.85,1$ and let
$w_i=((1-b_i)^3-(1-b_{i+1})^3)/6$. Then

$$
\Re A\ge
w_0\frac{0.885^2-0.426^2}{(1.045^2+0.426^2)^2}
-\sum_{i=1}^4\frac{w_i}{8(\cos(1.22 b_{i+1})-0.15 b_{i+1})^2}
>0.0204 .
$$

Since $|A|\le1/(6\cdot0.19^2)$ and
$|d^2-3|\le\delta=3(0.015^2/4)/(1-0.015^2/4)$, (III.6) gives

$$
\Re\mathcal K_0(t)
\le -t^2\left(3\cdot0.0204-
\frac{\delta/6+1.733^2\cdot0.015^2/24}{0.19^2}\right)
\le-0.059t^2 .
\tag{III.8}
$$

This also applies at the extended real grid points. There the stronger
bound $\Re\mathcal K_0(t)\le-0.30t^2$ follows directly. For real $w$ with
$|w|\le1.733\cdot0.20\cdot7$, the mean value theorem for the logarithm gives

$$
\Re f(iw)=\frac{\log(1-2u(1-\cos w))}{2u}
\le-\frac{1-\cos w}{1.04^2},
$$

with the limiting value when $u=0$. The logarithm's argument is
$\cos^2(w/2)+r^2\sin^2(w/2)\in(0,1.04^2]$, even when $u<0$.
Integrate $1-\cos w\ge w^2/2-w^4/24$
at $w=dztb$ and bound the midpoint correction using $|D_y|\ge0.34$.
The resulting decay coefficient is at least

$$
\frac{3}{1.04^2}\left(\frac16-\frac{(1.733\cdot0.20\cdot7)^2}{120}\right)
-\frac{1.733^2\cdot0.015^2}{24\cdot0.34^2}>0.30 .
$$

**The reference polynomial.** The function `logcaps` in
[bounds.py](../certificate/bounds.py) covers the real projections of
the discs by intervals and bounds the imaginary displacement squared
by $[0,R^2]$. The degree of $L$ in either $r$ or $z$ is at most three.
Thus, for either variable with the others real,

$$
\Re L(a+ic)=L(a)-\frac{c^2}{2}[L(a+1)+L(a-1)-2L(a)].
$$

For complex $x$, keep the even powers of $ic$ in
$\mathrm{He}_j(a+ic)=\sum_m\binom{j}{m}\mathrm{He}_{j-m}(a)(ic)^m$
and add $c^2/2$ for the change in the real part of $-x^2/2$.
The [interval calculation](../records/bounds.txt) bounds $\Re L$ above
by $-0.89,-0.89,-0.76$ for the three directions respectively.
Together with (III.8) this gives

$$
|G|\le1+(7/\pi)e^{7\cdot0.5}<100 .
$$

The strict denominator bound also gives analyticity on a neighborhood
of each disc, so differentiation under the integral is valid.

An [independent rational calculation](../checks/discs.py) constructs (III.3)
from $B,C,D,J_j$. It replaces $-\log(2\pi)/2$ by the upper bound $-0.9$
and reduces powers of $\sqrt3$ using $(\sqrt3)^2=3$. The remaining
dependence on $\sqrt3$ is affine, so the endpoints $1.732,1.733$ suffice.
For each complexified variable the resulting real part is a polynomial
in the three real coordinates and the squared imaginary displacement,
of degrees at most $3,3,5,2$. Tensor Bernstein coefficients on boxes
split at $x=0$ give upper bounds below $-0.59,-0.60,-0.42$ respectively.
See the [rational record](../records/discs.txt).

### III.4.3. The interpolation remainder

For real parameters $G$ is real by conjugate symmetry. The one-dimensional
interpolation remainder at a point $y$ is
$G^{(12)}(\xi)\prod_i(y-y_i)/12!$ for some real $\xi$ in the stencil.
Cauchy's estimate bounds the **entire quotient**

$$
\frac{|G^{(12)}(\xi)|}{12!}\le\frac{100}{R^{12}} .
$$

The factorial cancels exactly once. On the rescaled central cell,
$(j+t)(j+1-t)\le(j+1/2)^2$ for $0\le t\le1$.
Use
$I-P_rP_zP_x=(I-P_r)+P_r(I-P_z)+P_rP_z(I-P_x)$.
The error of the tensor interpolant of exact data satisfies

$$
\begin{aligned}
E_I\le{}&100\prod_{j=0}^5(j+1/2)^2
\big[(128\cdot0.12)^{-12}+1.69(1024\cdot0.016)^{-12}\\
&\qquad+1.69^2(32\cdot0.5)^{-12}\big]
<5.4\cdot10^{-8}.
\end{aligned}
\tag{III.9}
$$

## III.5. Certified evaluation at the nodes

[Fourier evaluation](../certificate/fourier.py) uses a Taylor polynomial
for the inner integral of (III.6) and Gauss–Legendre quadrature for the
outer integral of (III.7).

### III.5.1. Integrating the Taylor series

Write $D(h)=(\cosh(h/2)-r\sinh(h/2))^2$ in this calculation.
For $m\ge1$, $D^{(m)}(0)$ equals $-r$ for odd $m$ and $(1+r^2)/2$ for even
$m$. On the node grid, $d_m=256^mD^{(m)}(0)$ is an integer. The same is
true of $g_j=256^j(1/D)^{(j)}(0)$ by the recursion

$$
g_0=1,\qquad g_j=-\sum_{m=1}^j\binom jm d_m g_{j-m}.
$$

The program checks the binary64 enclosures of $g_j/(256^j j!)$ by
integer cross multiplication. Integration of the Taylor polynomial gives

$$
-d^2t^2\sum_{j=0}^{216}\frac{g_j(idzt)^j}{256^j j!}
\left(\frac1{(j+1)(j+2)(j+3)}-\frac{\alpha^2}{24(j+1)}\right).
$$

On $|h|\le3$, for real $|r|\le1.04$, the real part of
$\cosh(h/2)-r\sinh(h/2)$ is at least
$\cos(1.5)(\cosh(1.5)-1.04\sinh(1.5))>0$.
This gives $|f''|\le12000$. The ratio $|dzt|/3$ is below $0.81$,
so Cauchy's estimate bounds the omitted part of $\mathcal K_0$ by

$$
\varepsilon_K=(1.733\cdot7)^2(1/6+0.015^2/24)\,12000\,
\frac{0.81^{217}}{0.19}<10^{-12}.
$$

### III.5.2. Outer quadrature

Take complex $t$ within distance $0.4$ of a real point of $[0,7]$ at
extended real parameter values. The change in $D_y$ is at most $0.08$,
using the exponential representation as in Section III.4. Therefore

$$
|D_y|\ge(1-0.08/0.34)\cos(1.22b),\qquad
J=\frac{1}{1.22\cdot0.34}(1-0.08/0.34)^{-2}
$$

gives an upper bound $J$ for $\int_0^1 |f''(idztb)|\,db$ by integration
of the squared secant. The same bound holds when $t$ is multiplied by
any factor in $[0,1]$. Differentiate

$$
\mathcal K_0(t)=z^{-2}\left[\int_0^1 f(idztb)\,db
-\alpha^2 idzt f'(idzt)/24\right]
$$

and use $f'(h)=h\int_0^1 f''(hs)\,ds$. The derivative of the first term is

$$
-d^2t\int_0^1 b^2\int_0^1 f''(idztbs)\,ds\,db .
$$

For each $b$ the inner integral has modulus at most $J$ by the same
bound with $t$ replaced by $bt$. Since $\int_0^1 b^2\,db=1/3$, we obtain

$$
|\mathcal K_0'(t)|\le 1.733^2|t|
\left[J/3+(0.015^2/24)(J+0.26^{-2})\right]<5|t|
$$

for $t\ne0$, with derivative zero at $t=0$.
Integrating from the real center and using (III.8) bounds the modulus of
$\exp(\mathcal K_0-itx)$ by $\exp(0.4(5\cdot7.4+10.2))<2\cdot10^8$.

Conjugate symmetry reduces the integral to the real part on $[0,7]$
divided by $\pi$. The rule uses 21 panels of length $l=1/3$, with 16
nodes per panel. The integer polynomial $2^{16}P_{16}$ has 16 disjoint
sign-changing brackets on the rational grid of spacing $1/128$.
After 110 bisections, bound the change in its derivative by the bracket
width times the sum of absolute coefficients of its second derivative.
The weight formula $2/[(1-x^2)P'_{16}(x)^2]$ then gives interval weights.

By the Gauss remainder formula and Cauchy's derivative estimate, the
error per unit length in either real component is at most

$$
E_G=\frac{2\cdot10^8}{33\binom{32}{16}^2}(l/0.4)^{32}.
$$

At a real node (III.8) bounds the effect of replacing $\mathcal K_0$ by its
Taylor polynomial by $e^{\varepsilon_K}\varepsilon_K<2\varepsilon_K$.
Allowing for both components, the full analytic charge at a node is at
most $(7/3)(2E_G+2\varepsilon_K)<10^{-10}$.

### III.5.3. Rounding and the total density error

[Interval arithmetic](../certificate/outward.py) assumes IEEE 754 binary64
basic operations, square root, adjacent values, exact significand/exponent
decomposition and gradual underflow. Endpoints are widened by one adjacent
value after basic operations. Products use all four corners, denominators
are positive, and long sums use an explicit outward-rounded pairwise tree.
The value of $\pi$ is bracketed using Machin's formula and alternating
arctangent series. Rational constants are compared with their binary
representations.

For $1\le m\le2$, put $w=(m-1)/(m+1)$. The logarithm uses
$2\sum_{j=0}^{16}w^{2j+1}/(2j+1)$ with positive remainder at most $2^{-58}$.
Exponentials use repeated halving to $[0,1]$, a degree-18 series with
remainder below $2^{-55}$, repeated squaring and reciprocation when needed.
For sine and cosine, divide the chosen angle endpoint by 128, use degrees
19 and 18 on $[-1,1]$ with errors below $2^{-60}$, then double the angle
seven times. Enlarge both components by the original angle width since
both functions are 1-Lipschitz. For both exponential and trigonometric
argument reduction, the code reverses each binary shift to detect lost
subnormal bits and widens the affected endpoints outwards.

For each matrix product $AB$, round the lower endpoints down to multiples
of $2^{-44}$ to get $a,b$. Split each entry as
$h/2^{22}+\ell/2^{44}$ with $0\le\ell<2^{22}$. The code checks that
the sum of absolute products in each of the four integer dot products is
below $2^{53}$. Ordinary binary64 dot products or fused multiply-adds
therefore evaluate these integer products exactly. Recombine them
with outward rounding. To bound the difference, use

$$
AB-ab=(A-a)B+a(B-b).
$$

For the first term multiply the largest entry of $A-a$ by the largest
absolute column sum of $B$. For the second multiply the largest absolute
row sum of $a$ by the largest entry of $B-b$.

The computed interval radius about each stored midpoint must be below
$10^{-9}$. The [recorded maximum](../records/band.txt) is below
$2.79\cdot10^{-10}$. Combining high frequencies, the corrected midpoint
formula, interpolation, and the amplified node errors gives

$$
2\cdot10^{-7}+10^{-9}+E_I+1.69^3(10^{-9}+10^{-10})
\le 2.60291\cdot10^{-7}<10^{-6}.
\tag{III.10}
$$

Both the interval and rational calculations verify the budget. The
curvature computation conservatively widens the interpolated range by
$10^{-6}$ on each side.

## III.6. Summation, tails and final margin

### III.6.1. Positive sites with $|x_s|\le10$

For each cell let $[g_l,g_h]$ enclose the interpolant of the stored data.
Equation (III.10) allows the choices

$$
e_-=(10^{-6}-g_l)_+,\qquad e_+=(10^{-6}+g_h)_+ .
$$

To bound $L$ on the cell, `logbox` uses the endpoint values of its
Hermite coefficients, whose signs are fixed and magnitudes are monotone
for $r,z\ge0$. It bounds the Hermite polynomials by translation from the
cell midpoint. If $L\in[L_l,L_h]$, use $e^{-L_l}$ for an upper bound on
$1/a$ and $e^{L_h}$ for an upper bound on $a$ in (III.2).

Since $\sigma>1200$, the number of lattice sites per $x$ cell divided by
$\sigma$ is at most $\Delta=1/32+1/1200$. For each fixed $(r,z)$ cell,
let $U_i,V_i$ be upper bounds from the first and second lines of (III.2) in
its $i$th $x$ cell. The cost in (III.1) is bounded by

$$
(v_{\max}+1/4)\Delta\sum_i U_i+
1.415v_{\max}\sqrt{\Delta\sum_i V_i},
\qquad v_{\max}=1/z_{\min}^2.
$$

Subtract this from the lower endpoint of (III.4), using the minimum $u$,
minimum $r^2$ in the positive term, and maximum $r^2,z^2$ in the
subtracted term. This covers $128\cdot108\cdot640=8{,}847{,}360$ cells.

### III.6.2. Positive sites outside the window

Each independent centered summand of $X$ has magnitude below
$1.733/\sqrt{26.9}<0.335$. The variances sum to 1.
For $b=0.335$, bounding the exponential series of each summand from
degree two onward by its second moment times powers of $b$ gives, for
$t\ge10$,

$$
\Pr(|X|>t)\le 2\exp\left(\frac{e^{4.4b}-1-4.4b}{b^2}-4.4t\right)
\le P_* e^{-4.4(t-10)},\qquad P_*=3.3\cdot10^{-12}.
\tag{III.11}
$$

On positive sites $nP_s\le2$ by the conditional mass bound in
[the finite and sparse proof](finite-and-sparse.md), so $Y_s<27$.
Clip $\log Y_s$ from below at $-40-|x_s|$. The clipped logarithm differs
from $L(x_s)$ by at most

$$
|L(x_s)|+40+|x_s|\le400(|x_s|/10)^5 .
$$

To check this last inequality, replace the Hermite coefficients and
monomials by their absolute values, evaluate at 10 with $r=1$,
$z=0.193$, and scale every power by $(|x_s|/10)^5$.

In the expansion of $\mathbb E Z^8$, each distinct index must occur
at least twice. With $j$ distinct indices, each term has absolute
expectation at most $u^j$ and the number of terms is at most
$\binom nj j^8$. Thus $\mathbb E Z^8\le v^4\sum_{j=1}^4 j^8/j!<4000v^4$
and $\|W\|_4\le8v+\sqrt{8v}+v<10v$.
Integrating (III.11) gives

$$
\mathbb E[(|X|/10)^{20/3}\mathbf 1_{\{|X|>10\}}]
\le P_*\left(1+\frac{2/3}{4.4-2/3}\right)<1.2P_* .
$$

Here the derivative of $(t/10)^{20/3}$ is bounded by
$(2/3)e^{(2/3)(t-10)}$ for $t\ge10$. Hölder's inequality now bounds
the cost for the clipped error by
$10\cdot128\cdot400(1.2P_*)^{3/4}<0.002$.

For the correction due to clipping, $0<y<e^{-40-|x|}$ implies
$y\log^2 y\le(40+|x|)^2e^{-40-|x|}$. Sum this decreasing function along
the two translated half-lattices of spacing $1/\sigma$, charging the
first point and an integral on each side. The mean square of the
correction is bounded by

$$
2e^{-50}(2500/1200+2500+100+2).
$$

Its square root times $\sqrt2\,v$ is below $0.0001$.

### III.6.3. The zero atom

Treat $s=0$ separately regardless of its standardized position.
We have $P_0=q^n\le e^{-v}$, $0\le W_0\le4v^2$ and
$\log Y_0\ge n\log q\ge-v/q^2\ge-4v$.
Since $|x_0|=\sqrt{\tau v}/q\le1.734\sqrt v$, (III.3) gives
$|L(x_0)|\le10v$. The function `tails` in
[bounds.py](../certificate/bounds.py) checks this by taking the absolute
monomial sums in $\mathrm{He}_j(x_0)/v^{j/2}$, bounded recursively by
$g_0=1$, $g_1=1.734$ and $g_{j+1}=1.734g_j+jg_{j-1}/26.9$.
After division of (III.3) by $v$, the remaining powers of $z$ are
nonnegative, so $z\le0.193$ suffices.

The negative contribution from this atom is at most
$56v^3e^{-v}<0.0001$. A total charge of $0.004$ covers the atom and
the two estimates outside the window.

### III.6.4. The recorded lower bounds

For each strip $j/8\le r\le(j+1)/8$,
[the full computation](../records/band.txt) gives the following lower
bounds after the central error and before the final charge. Values are
rounded down to units of $10^{-6}$.

| Strip index $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Lower bound in millionths | 74,568 | 76,542 | 83,952 | 96,717 | 114,537 | 136,026 | 133,243 | 93,629 |

Taking the smallest bound and subtracting the common charge proves

$$
F\ge0.074568-0.004=0.070568>0.07056 .
$$

[Back to the theorem and verification instructions](../README.md)
