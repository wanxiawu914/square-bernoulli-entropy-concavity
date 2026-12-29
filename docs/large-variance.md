# Large variance by exponential tilting

**Claim.** For $0<p\le 1/2$ and $v=np(1-p)\ge128$,

$$
F=-p^2(1-p)^2 H_n''(p)>0.060.
$$

The proof estimates each central probability after changing the Bernoulli
parameters so that the corresponding sum is at its mean. A polynomial
approximation then allows us to take expectations using moments of the
original distribution. The error bounds below are uniform in $n$, including
the case where $p$ tends to zero with $v$ fixed.

[The saddle-point verifier](../certificate/saddle.py) uses rational numbers
and intervals with endpoints in $2^{-80}\mathbb Z$. It rounds products,
quotients and square roots outwards using integer arithmetic. The
[algebra check](../certificate/algebra.py) verifies the required polynomial
identities over the rationals. The two outputs are recorded in
[saddle.txt](../records/saddle.txt) and [algebra.txt](../records/algebra.txt).

## IV.1. Removing the Gaussian contribution

Write $q=1-p$, $u=pq$, $r=1-2p$, $w_j=2j-1$, $S=\sum_j w_j B_j$,
$P_s=\Pr(S=s)$, $Z=\sum_j B_j-np$ and $W=Z^2-rZ-v$. Define

$$
m^2=\frac{4n^2-1}{3},\qquad \sigma=m\sqrt v,\qquad
\tau=\frac{n^2}{m^2},\qquad
X=\frac{S-n^2p}{\sigma},\qquad Y=\frac{X}{\sqrt v}.
$$

The [curvature identity and projection](finite-and-sparse.md) give
$F\ge\tau v+\mathbb E[W\log P_S]$. Since
$W=2\sum_{i<j}(B_i-p)(B_j-p)$, independence gives
$\mathbb EW=0$, $\mathbb EW^2=2n(n-1)u^2$ and

$$
\mathbb E[WX^2]=\frac{4u^2}{\sigma^2}\sum_{i<j}w_iw_j
=2\tau v-2u.
$$

For a lattice site $s$, let $X_s,Y_s$ denote the corresponding values of
$X,Y$. Put $\mathcal R_s=\sqrt{2\pi}\,\sigma P_s e^{X_s^2/2}$. Then

$$
F\ge u+\mathbb E[W\log\mathcal R_S].
\tag{IV.1}
$$

Set $y_j=w_j/m$ and $M_i=n^{-1}\sum_j y_j^i$. We have
$n\ge4v\ge512$, $y_j^2<3$, $M_2=1$ and $M_3<1.302$.
The points $(j-1/2)/n$ are the midpoints of the uniform partition of
$[0,1]$. Convexity and the midpoint error bound for $x^i$ yield, for
$2\le i\le64$,

$$
(\sqrt3)^i\left(\frac{1}{i+1}-\frac{i(i-1)}{24\cdot512^2}\right)
\le M_i
\le \left(\frac{3}{1-1/(4\cdot512^2)}\right)^{i/2}\frac1{i+1}.
$$

The verifier uses $M_2=1$ exactly.

## IV.2. The tilted law

Let $D=0.9$. For $|d|\le D$, set

$$
\begin{aligned}
f(h)&=\frac{\log(q+pe^h)-ph}{u},&
k(d)&=\frac1v\log\mathbb E e^{dvY}=\frac1n\sum_j f(dy_j),\\
z&=k'(d),& J&=k''(d),\\
T&=k'''(d),& U&=k''''(d),
\end{aligned}
$$

and $I_d=dz-k(d)=\int_0^d tJ(t)\,dt$. Under the change of measure with
density $e^{dvY-vk(d)}$, the Bernoulli variables remain independent. Their
new probabilities $p_j$ and variances $u_j$ satisfy

$$
\frac{p_j}{1-p_j}=\frac{p e^{dy_j}}q,\qquad
\frac{u_j}u=f''(dy_j)=
\frac{1}{(\cosh(dy_j/2)-r\sinh(dy_j/2))^2}.
$$

The last ratio lies between $e^{-|d|y_j}$ and $e^{|d|y_j}$. Apply Jensen's
inequality with weights $y_j^2/n$ to obtain

$$
0.307<e^{-1.302|d|}\le J(d)\le e^{1.56}<4.8.
$$

The **central window** consists of the sites with
$Y_s\in[k'(-D),k'(D)]$. For each such site there is a unique $d$ with
$z=Y_s$. Under the tilted law $\Pr_d$, $S$ has mean $s$ and variance
$\sigma^2J$. In particular $s>0$. Changing measure back gives

$$
\log\mathcal R_s
=v(z^2/2-I_d)-\tfrac12\log J+\log Q_d,\qquad
Q_d=\sqrt{2\pi}\,\sigma\sqrt J\,\Pr_d(S=s).
\tag{IV.2}
$$

## IV.3. The local probability at the tilted mean

Write $H=3/(vJ)<0.077$ and $b_j=y_j/\sqrt{vJ}$. Thus $b_j^2<H$ and
$\sum_j u_j b_j^2=1$. The third and fourth cumulants of
$(S-s)/(\sigma\sqrt J)$ under the tilted law are

$$
\kappa_3=\frac{T}{\sqrt v\,J^{3/2}},\qquad
\kappa_4=\frac{U}{vJ^2}.
$$

They satisfy $|\kappa_3|\le\sqrt H$ and $|\kappa_4|\le H$ by summing the
individual cumulants $u_j(1-2p_j)b_j^3$ and $u_j(1-6u_j)b_j^4$. We prove

$$
\left|\log Q_d-\frac C v\right|\le1.18H^2,\qquad
C=\frac{3JU-5T^2}{24J^3}.
\tag{IV.3}
$$

Let $\phi(t)$ be the characteristic function of the tilted standardized
sum. Fourier inversion gives $Q_d$ as the integral of $\Re\phi(t)$ against
$dt/\sqrt{2\pi}$ over $|t|\le\pi\sigma\sqrt J$. Write
$\theta=t/(\sigma\sqrt J)$.

### IV.3.1. Central frequencies

For $|t|\le1.5/\sqrt H$, write
$\Re\phi(t)=e^{-t^2/2+E}\cos\Phi$ with continuous phase vanishing at zero.
Put $E_0=\kappa_4 t^4/24$ and $\Phi_0=-\kappa_3t^3/6$. The following
estimates use only one Bernoulli factor at a time.

$$
\begin{aligned}
|E-E_0|&\le0.0025H^2t^6,&
-0.0265Ht^4&\le E\le Ht^4/24,\\
|\Phi-\Phi_0|&\le0.01H^{3/2}|t|^5,&
|\Phi|,\ |\Phi_0|&\le\sqrt H\,|t|^3/6.
\end{aligned}
$$

Indeed, for one factor set $w=b_jt$, $h=w^2$ and

$$
a=\frac{1-\cos w}{h},\qquad b=\frac{1/2-a}{h},\qquad
c=\frac{1/24-b}{h},\qquad \xi=2u_jah
$$

with removable singularities filled in by continuity. Its log modulus
plus $u_jh/2$ is

$$
\tfrac12\log(1-\xi)+u_jh/2
=u_jh^2(1/24-u_j/4+hL),\qquad
L=-c+u_j b(1/2+a)-4u_j^2a^3
\sum_{\ell\ge0}\frac{\xi^\ell}{\ell+3}.
$$

The derivative of the centered phase with respect to $w$, plus
$u_j(1-2p_j)h/2$, equals
$u_j(1-2p_j)h^2(b-u_ja)/(1-\xi)$.
The function `scalar` covers $[0,1/4]\times[0,9/4]$ in $(u_j,h)$ by
$128^2$ rectangles. It bounds $a,b,c$ by the alternating cosine series and
the sum from $\ell=12$ onwards by $\xi^{12}/(15(1-\xi))$. The resulting
bounds are $|L|<0.0025$, $1/24-u_j/4+hL>-0.0265$ and
$|(1-2p_j)(b-u_ja)/(1-\xi)|<0.05$. Integrating the last bound yields
the factor $0.01$. The upper bound on $E$ follows from
$\log(1-\xi)\le-\xi$ and $b\le1/24$. The phase bound uses
$1-\xi\ge1-2u_j\ge|1-2p_j|$ and $a\le1/2$. Summing uses
$\sum_j u_j|b_j|^k\le H^{(k-2)/2}$ for $k\ge2$.

Subtract $1+E_0-\Phi_0^2/2$ from $e^E\cos\Phi$. The difference equals

$$
(e^E-1-E)\cos\Phi+(E-E_0)+E(\cos\Phi-1)
+(\cos\Phi-1+\Phi^2/2)+(\Phi_0^2-\Phi^2)/2.
$$

Integrate against the standard normal density. Since $E\le(3/32)t^2$,
the combined absolute contribution of the first, second and fifth terms,
divided by $H^2$, is at most

$$
A=\frac{105}{1152(13/16)^{9/2}}+0.0025\cdot15+0.01\cdot105/6.
$$

For the third term use the two signs of $E$ separately. For the fourth use
$0\le\cos x-1+x^2/2\le x^4/24$. The total upper and lower errors in
units of $H^2$ are bounded respectively by

$$
A+0.0265\cdot945/72+10395/31104<1.13,\qquad
A+945/1728<1.
$$

The normal integral of the comparison polynomial over the whole line is
$1+\kappa_4/8-5\kappa_3^2/24=1+C/v$.

### IV.3.2. Remaining frequencies near zero

For $|t|>1.5/\sqrt H$ and $|\theta|\le\pi/(2n)$,

$$
|\phi(t)|\le\exp\left(-2\sum_j u_j\sin^2(w_j\theta/2)\right).
$$

Split this region at $|t|=2.25/\sqrt H$. In the first part
$|w_j\theta/2|\le1.125$ and in the second it is at most $\pi/2$.
The bounds $\sin x/x\ge1-x^2/6$ and $\sin x/x\ge2/\pi$ on the
respective intervals give $|\phi(t)|\le e^{-ct^2/2}$ with $c=0.57,0.4$.

For the two-sided tail starting at $a$ use
$0.8e^{-ca^2/2}/(ca)$ in the inversion normalization. For the omitted
Gaussian polynomial use $a=1.5/\sqrt H$ and

$$
\int_a^\infty t^j e^{-t^2/2}\,dt
\le\frac{a^{j-1}e^{-a^2/2}}{1-7/a^2},\qquad 0\le j\le6.
$$

This follows by integration by parts and $t^{j-2}\le t^j/a^2$.
The constant term may use the sharper ordinary Gaussian tail. After
division by $H^2$, each bound increases with $H$ up to $0.077$, as is
seen by logarithmic differentiation. Evaluating there, `analytic` bounds
the sum of these tails by $0.013H^2$.

### IV.3.3. Frequencies away from zero, uniformly in the length

By symmetry take $\pi/(2n)\le\theta\le\pi$. Every prefix satisfies

$$
\sum_{j=1}^i\cos(w_j\theta)
=\frac{\sin(2i\theta)}{2\sin\theta}\le\min(i,0.32n),
$$

where the quotient at $\pi$ is understood by continuity. Within
$\pi/(2n)$ of $\pi$ the sum is nonpositive. Elsewhere use
$2\sin(\pi/(2n))>1/(0.32n)$.
Since $u_j/u\ge e^{-1.56(j-1/2)/n}$, summation by parts against these
decreasing lower weights gives

$$
\frac1v\sum_j u_j(1-\cos(w_j\theta))
\ge\int_{0.32}^1 e^{-1.56x}\,dx-\frac1n>0.25.
$$

Indeed the prefix lower bounds for the unweighted deficits are
$(i-0.32n)_+$. Their increments assign one unit per full cell after
$0.32$ and the appropriate fraction in the cut cell. Replacing midpoint
values by the integrand costs at most $1.56/(2n)$.

When $p\ge0.01$, $n\le102v$. Multiplying $e^{-v/4}$ by
$\sqrt{2\pi}\,\sigma\sqrt J$ therefore suffices. For $p<0.01$ the length
can be arbitrarily large. Introduce

$$
h_j=p e^{dy_j}/q,\qquad A_0=\prod_j(1+h_j)^{-1},\qquad
G(\theta)=\sum_j\log(1+h_j e^{iw_j\theta}).
$$

The uncentered characteristic function is $A_0 e^G$. For $d\le0$,
$J\le1$ and $h_j\le1.02p$. For $d\ge0$, $h_j\le4.85p$ and
$u_j\ge u$, so the prefix estimate at $i=n$ gives decay $e^{-0.68v}$.
Take $(c,L)=(0.25,1.05)$ and $(0.68,5.2)$ respectively. In either case
$A_0\le e^{-cv}$, since $\log(1+h_j)\ge u_j$ and
$\sum_j u_j\ge cv$. Also $|A_0e^G|\le e^{-cv}$ on the region under
consideration.

With normalized circle measure, $\|G\|_2\le\sqrt n Lp$ and each
positive-frequency coefficient of $G$ has modulus at most $Lp$.
In fact, for each power $\ell$ in the logarithm series the frequencies
$\ell w_j$ are distinct. Apply orthogonality at that power and sum over
$\ell$, using $\sum_{\ell\ge1}(\max_j h_j)^\ell/\ell\le Lp$.

For $0\le\alpha\le1$ we have
$|A_0e^{\alpha G}|=A_0^{1-\alpha}|A_0e^G|^\alpha\le e^{-cv}$.
The integral Taylor formula therefore gives

$$
|A_0(e^G-1-G)|=
\left|G^2\int_0^1(1-\alpha)A_0e^{\alpha G}\,d\alpha\right|
\le e^{-cv}|G|^2/2.
$$

The constant term
has zero full-circle coefficient at $s>0$. Adding back the coefficient
of $G$ and bounding the omitted interval $|\theta|<\pi/(2n)$ by its
relative length gives the total bound

$$
\sqrt{2\pi}\,\sigma\sqrt J\, e^{-cv}
\left(\frac{n(Lp)^2}{2}+Lp+\frac{1+nLp}{2n}\right).
$$

As $np\le v/0.99$, the parentheses are at most $6v^2/n$ and
$200v^2/n$ in the respective cases. Using $\sigma<1.155n\sqrt v$,
`analytic` checks that each of the three cases contributes less than
$0.001H^2$. After division by $H^2$, all the polynomial times
exponential bounds decrease for $v\ge128$.

Together the three frequency regions give
$-1.02H^2\le Q_d-1-C/v\le1.15H^2$. Now $|C/v|\le H/3$.
For $x=Q_d-1$, $|x|\le H(1/3+1.15H)<1$. The inequalities

$$
x-\frac{x^2}{2(1-|x|)}\le\log(1+x)\le x
$$

give (IV.3).

## IV.4. Polynomial approximation on the central window

Let $P,B,R$ be the Taylor polynomials in $z$ at zero of $z^2/2-I_d$,
$-\tfrac12\log J$ and $C$, of degrees $6,4,2$ respectively. Define

$$
\mathcal P(y)=vP(y)+B(y)+R(y)/v.
$$

The verifier bounds the error in replacing the three smooth terms of (IV.2)
and (IV.3) by $\mathcal P(Y)$ using polynomials in $t=d/D$ with interval
remainders. The next steps explain both the cancellations used near zero
and the uniformity between grid points.

### IV.4.1. Exact low-order coefficients

For $j\ge2$ let $g_j(r)=f^{(j)}(0)/j!$. Differentiation with respect to
the log odds gives

$$
g_2=\tfrac12,\qquad
(j+1)g_{j+1}=r g_j-\tfrac12(1-r^2)g'_j.
$$

Thus $g_j$ is a polynomial of degree at most $j-2$ and
$k^{(j)}(0)=j!\,g_j M_j$. These polynomials extend to $r=1$ by
continuity. For interval evaluation `cumulant_data` bounds the derivative
by the largest absolute Bernstein coefficient on $[0,1]$ and `cumulants`
adds this Lipschitz bound times the radius to a midpoint enclosure.

The [algebra check](../certificate/algebra.py) independently compares
$u j! g_j(1-2p)$, coefficient by coefficient for $2\le j\le64$, with

$$
\left.\partial_h^j\log(1+p(e^h-1))\right|_{h=0}
=\sum_{i=1}^j(-1)^{i-1}(i-1)!\,
\left\{\begin{matrix}j\\i\end{matrix}\right\}p^i,
$$

where the braces denote Stirling numbers of the second kind.

For the smooth terms put

$$
\begin{aligned}
A_1&=z^2/2-dz+k-P(z),\\
A_2&=-T-2J^2B'(z),\\
A_3&=3JU-5T^2-24J^3R(z).
\end{aligned}
$$

The coefficients of $P,B,R$ in `polynomials` can be obtained from
$\partial_z(z^2/2-I_d)=z-d$, $\partial_z d=1/J$ and the formula for
$C$. In particular $P$ starts at degree three, and $B$ is the expansion
of $\tfrac12\log(1-P''(z))$ through degree four with $B(0)=0$.
Write $c_j=k^{(j)}(0)$ for $3\le j\le6$. The algebra check treats
$c_3,c_4,c_5,c_6$ as independent indeterminates and substitutes

$$
k_6(d)=\frac{d^2}{2}+\frac{c_3d^3}{6}+\frac{c_4d^4}{24}
+\frac{c_5d^5}{120}+\frac{c_6d^6}{720}
$$

for $k(d)$ in the implemented coefficient formulas. The four
coefficient variables in `formal` correspond to the $c_j$ in increasing
order. Its formal variable represents the unscaled tilt $d$.
Exact rational polynomial arithmetic verifies that $A_1,A_2,A_3$ vanish
through degrees $6,3,2$, respectively. Terms of $k$ of degree at least
seven first affect these three expressions at degrees at least $7,4,3$,
so the truncation suffices. In particular the zeros are established by
identities. The interval test in `cancels` is an additional consistency
check.

### IV.4.2. The remainder in the tilt variable

For $a=0,\ldots,4$, `k_functions` builds the expansion of $k^{(a)}(Dt)$
from the terms of $k$ through degree 64. On $|h|=2.8$,

$$
|f''(h)|=|q e^{-h/2}+p e^{h/2}|^{-2}
\le e^{2.8}/\cos^2(1.4)<640,
$$

by taking the real part of the denominator before squaring. Cauchy's
estimate therefore gives
$|g_j|\le640/[j(j-1)2.8^{j-2}]$. Since $M_j\le1.733^j$, an upper bound on
the coefficient for the first omitted index $j=65$ after $a$ derivatives
is

$$
2560\left(\frac{1.733D}{2.8}\right)^{63}
D^{2-a}65^{\max(0,a-2)}.
$$

The ratio of successive majorants is less than $2/3$, so three times
this bound covers the entire tail. The code retains powers below $28$
explicitly. Higher terms are included in an interval coefficient of
$t^{28}$ by summing absolute coefficient bounds, valid for $|t|\le1$.
Products use the same rule. After removal of the exact zeros, the last
term in $A_i/t^{m_i}$ has the form of an interval times $t^{28-m_i}$,
where $(m_1,m_2,m_3)=(7,4,3)$.

### IV.4.3. Covering the bias variable

For fixed weights, the coefficient of $t^\ell$ in the three residuals
$A_1,A_2,A_3$ has degree at most $\ell-2,\ell+1,\ell+2$ in $r$,
respectively. This follows by multiplication using $\deg g_j\le j-2$
and the degrees of the coefficients of $z^i$ in $P,B,R$, at most
$i-2,i,i+2$ for their nonzero terms. Hence for fixed $t$ the explicit
part of each quotient $A_i/t^{m_i}$ has degree at most 29 in $r$.
The interval remainder is bounded separately over 64 full subintervals
of each group in the table below.

Normalize the group affinely to $x\in[0,1]$. Use grid points
$x=w^2(3-2w)$ with $w=j/80$, $0\le j\le80$. For
$\theta=2\arcsin\sqrt{x}$,

$$
\left|\frac{d\theta}{dw}\right|
=\frac{6}{\sqrt{(3-2w)(1+2w)}}\le\sqrt{12}.
$$

Every angle is within $\sqrt3/80$ of a grid angle. After the substitution
$x=(1-\cos\theta)/2$, the explicit polynomial becomes a trigonometric
polynomial of degree at most 29. Its supremum on $[0,\pi]$ equals the
global supremum in absolute value. At a maximizer the derivative vanishes,
including at the endpoints. Bernstein's inequality applied twice bounds its
second derivative in supremum norm by $29^2$ times that supremum. Taylor's
theorem thus converts the grid maximum to a uniform bound by the factor

$$
\left(1-\frac{3\cdot29^2}{2\cdot80^2}\right)^{-1}.
$$

For each grid angle, `absbox` bounds the explicit polynomial on each
$t$ interval by its midpoint enclosure plus the radius times an interval
bound for its derivative. The code uses 48 intervals on each of
$[0,1]$ and $[-1,0]$.

### IV.4.4. Converting the pointwise bounds to norms

At fixed $n,d$, differentiation of the variance ratio gives

$$
\partial_r(u_j/u)=
\frac{2\sinh(dy_j/2)}
     {(\cosh(dy_j/2)-r\sinh(dy_j/2))^3}.
$$

The denominator is positive for $0\le r\le1$, with the ratio at $r=1$
understood by continuity. Since $y_j>0$, the derivative has the sign of $d$.
Thus $J(d)=n^{-1}\sum_j y_j^2 u_j/u$ increases with $r$ for $d>0$
and decreases for $d<0$. So do $z/t=D\int_0^1J(sd)\,ds$ and
$I_d=d^2\int_0^1sJ(sd)\,ds$ on their respective branches. The verifier
can therefore enclose these quantities using the endpoints of each
$r$ group. Write $a_i$ for the cell bounds on $|A_i/t^{m_i}|$.
The errors in $z^2/2-I_d$, $-\tfrac12\log J$ and $C$ are bounded
respectively by $\rho_1|z|^7,\rho_2|z|^5,\rho_3|z|^3$ with

$$
\rho_1=\frac{a_1}{(z/t)^7},\qquad
\rho_2=\frac{D}{5(z/t)^5}\sup_{s\text{ between }0\text{ and }t}
\frac{a_2(s)}{2J(Ds)},\qquad
\rho_3=\frac{a_3}{24J^3(z/t)^3}.
$$

The middle bound integrates the derivative
$\partial_d(-\tfrac12\log J-B(z))=A_2/(2J)$ away from zero.
Use the continuous extension of $z/t$ at zero. Since $z=X/\sqrt v$ in
the window, the scaled error satisfies

$$
v\,\big|v(z^2/2-I_d)-\tfrac12\log J+C/v-\mathcal P(Y)\big|
\le v^{-3/2}\big(\rho_1|X|^7+\rho_2|X|^5+\rho_3|X|^3\big).
$$

Let $\mathcal C$ be the event that $S$ lies in the central window.
For each cell let $I_{\min}$ be the lower bound on $I_d$ at the endpoint
nearest zero, and let $z_{\max}$ bound $|z|$ at the far endpoint. A
one-sided Chernoff bound gives

$$
\mathbb E[X^{2j}\mathbf1_{\rm cell}]
\le v^j z_{\max}^{2j}e^{-vI_{\min}}.
$$

When $128I_{\min}\ge j$, this bound decreases with $v$ and may be
evaluated at $128$. Otherwise use the global moment bound.
The cumulants of $X$ for $j\ge2$ are
$j!g_j M_j v^{1-j/2}$. Using their absolute bounds in the usual
moment recurrence, `moment_bounds` obtains

$$
\mathbb EX^6\le16,\qquad \mathbb EX^{10}\le1074,\qquad
\mathbb EX^{14}\le192360.
$$

Assign common cell boundaries to one cell each. To bound a sum of cell
moments weighted by $\rho_i^2$, `norm_cap` fills the cells in descending
order of weight, respecting the cell bounds and the global moment budget.
This maximizes the linear upper bound, since mass assigned to a lower
weight can always be transferred to a higher weight with unused capacity.
The three square roots add by the triangle inequality. The resulting
bound `smooth-hi` is for

$$
v\left\|\left[v(z^2/2-I_d)-\tfrac12\log J+C/v-\mathcal P(Y)\right]
\mathbf1_{\mathcal C}\right\|_2.
$$

For $J^{-4}$ start with $1$ and track the running maximum of the upper
bounds separately on each branch away from zero. Charge each increase
to the probability of reaching the corresponding cell or going farther,
bounded by $e^{-128I_{\min}}$. The square root of this expectation bound
is `inv-hi`. By (IV.3) the bound `log-hi` on
$v\|(\log Q_d-C/v)\mathbf1_{\mathcal C}\|_2$ is at most
$1.18\cdot9/128$ times `inv-hi`. The exponential bounds in this step
use reciprocals of positive Taylor partial sums.

## IV.5. Expectation of the polynomial

The main term in (IV.1) is $u+\mathbb E[W\mathcal P(Y)]$. In computing it,
freeze $Y=(S-n^2p)/(mv)$ as a function of $S$, as well as the polynomial
coefficients, at the reference parameter $p$. Vary only the law, with
parameter $p'$. Use the differential operators
$D_{p'}=p'(1-p')\partial_{p'}$ and
$\mathcal T_{p'}=p'^2(1-p')^2\partial_{p'}^2$. For any fixed function
$g(S)$,

$$
\left.\mathcal T_{p'}\mathbb E_{p'}g(S)\right|_{p'=p}
=\mathbb E[Wg(S)].
$$

The function `principal` carries the triple of value, $D_{p'}$ derivative
and $\mathcal T_{p'}$ derivative at $p'=p$ through the moment recurrence

$$
\mu_0=1,\qquad \mu_i=\sum_{j=1}^i
\binom{i-1}{j-1}\kappa_j(Y)\mu_{i-j}.
$$

For products, the third entry includes twice the product of the first
derivatives. The first cumulant has triple $(0,\sqrt\tau,0)$. For $j\ge2$
let $b_i=i!g_i(r)$. The triple for the $j$th cumulant is

$$
\frac{M_j}{v^{j-1}}\left(b_j,\ b_{j+1},\ b_{j+2}-r b_{j+1}\right).
$$

This follows by differentiating Bernoulli cumulants in the log odds,
using $\mathcal T_{p'}=D_{p'}^2-(1-2p')D_{p'}$.
The class `Split` stores a constant plus an interval times $1/v$, using
$0\le1/v\le1/128$ for higher powers. For $i\ge3$ the third component of
$\mu_i$ has zero constant term, since two differentiations can remove
at most two factors of the zero first cumulant. The code checks this
before canceling the multiplier $v$ in $vP(Y)$. It computes `base-lo`
over 64 subintervals per group.

## IV.6. Outside the central window

Integrating $J(d)\ge e^{-1.302|d|}$ yields $I_{\pm D}>0.19$. In the
opposite direction, use $J(d)\le n^{-1}\sum_j y_j^2e^{|d|y_j}$
and $M_j\le1.302\cdot1.733^{j-3}$ for $j\ge3$. With $b=1.733$,

$$
k(\pm D)\le\frac{D^2}2+
\frac{1.302}{b}\left(\frac{e^{bD}-1-bD}{b^2}-\frac{D^2}2\right)<0.71.
$$

Consequently $\Pr(\mathcal C^c)\le2e^{-0.19v}$ and
$\Pr(|Y|>t)\le2e^{v(0.71-0.9t)}$ for $t\ge1$. Integrate the latter
against $8t^7\,dt$ and use $t^7\le e^{7(t-1)}$ to get

$$
\mathbb E[\max(1,|Y|^8)\mathbf1_{\mathcal C^c}]
\le2e^{-0.19v}\left(1+\frac8{Dv-7}\right)\le2.2e^{-0.19v}.
$$

On each group the verifier bounds the sum of absolute coefficients of
$P,B,R$, weighted by $1,1/v,1/v^2$, by $0.70$. Thus
$|\mathcal P(Y)|\le0.70v\max(1,|Y|^6)$. For $s>0$ use the
[mass bound](finite-and-sparse.md) $nP_s\le2$ and replace $\log(nP_s)$
temporarily by $\max(\log(nP_s),-v)$. Since
$0<\log(\sqrt{2\pi}\sigma/n)<0.3v$, the absolute residual
$|\log\mathcal R_s-\mathcal P(Y_s)|$ after this replacement is at most
$2.5v\max(1,|Y_s|^6)$.

To control the weight, expand $\mathbb EZ^8$. Each nonzero term uses
at most four distinct indices and each index occurs at least twice.
The absolute moment of a centered Bernoulli variable of any order at
least two is at most $u$. Therefore

$$
\mathbb E Z^8\le\sum_{j=1}^4\frac{j^8}{j!}v^j<4000v^4.
$$

It follows that $\|W\|_4\le8v+\sqrt{8v}+v<10v$. Hölder's inequality now
bounds the loss from the clipped residual by

$$
25v^2(2.2e^{-0.19v})^{3/4}<0.009.
$$

For the clipping error use Cauchy–Schwarz and
$n^{-1}\sum_{s\ge1}(1+s/n)^{-2}\le1$ to get

$$
\sum_{s>0}\sqrt{P_s/n}\le\sqrt{\mathbb E(1+S/n)^2}
=\sqrt{(1+np)^2+v(4-1/n^2)/3}\le\sqrt6\,v.
$$

For $0<x\le e^{-v}$, $\sqrt x\log^2 x\le v^2 e^{-v/2}$.
Taking $x=nP_s$ bounds the mean square of the clipping error by
$\sqrt6 v^3e^{-v/2}$. Multiplication by $\mathbb EW^2<2v^2$ gives a
bound below $0.0002^2$ for the squared weighted loss.

The site $s=0$ always lies outside the window. Here
$0<W_0=n(n-1)p^2\le4v^2$, $|Y_0|=\sqrt\tau/q<1.734$,
$P_0=q^n\le e^{-v}$ and $\log(nP_0)\ge-np/q\ge-4v$. Thus the negative
contribution at this site costs at most

$$
4(4+1.2\cdot1.734^6)v^3e^{-v}<160v^3e^{-v}<10^{-46}.
$$

The last estimate uses the decreasing function $v^3e^{-v}$ and the sum
through degree 128 of the positive series for $e^{128}$, as checked in
the algebra module. The saddle verifier itself uses the same coefficient
160 with a conservative allowance of $0.0001$. The combined allowance
for all sites outside the window is $0.011$.

## IV.7. Combining the bounds

By (IV.1), Cauchy–Schwarz and $\|W\|_2<1.415v$, the lower bound is the main
term minus $1.415$ times the sum of the two scaled norm bounds and minus
$0.011$. The table shows the [computed bounds](../records/saddle.txt) in
millionths. The last column uses the full internal intervals before display
rounding.

| Range of $r$ | Main term, lower | Smooth error, upper | Local log error, upper | $F$, lower |
|---|---:|---:|---:|---:|
| $[0,1/4]$ | 236606 | 3638 | 92706 | 89280 |
| $[1/4,1/2]$ | 243520 | 12134 | 99502 | 74557 |
| $[1/2,3/4]$ | 273176 | 33528 | 108815 | 60762 |
| $[3/4,7/8]$ | 334823 | 52182 | 114030 | 88633 |
| $[7/8,15/16]$ | 373346 | 64529 | 116795 | 105773 |
| $[15/16,1]$ | 389799 | 80811 | 119672 | 95116 |

The smallest lower bound is $0.060762$, proving the claim throughout
$v\ge128$. This includes the common boundary with the
[intermediate variance estimate](variance-band.md).
