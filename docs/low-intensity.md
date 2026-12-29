# Conditioning on the number of selected terms

**Claim.** For every integer $n\ge 201$ and $5/2\le \lambda=np\le 32$,

$$
F=-p^2(1-p)^2 H_n''(p)>0.01765.
$$

We bound the conditional laws at each value of the count $K$. The parity of
the sum lets us integrate these laws on two fixed grids. Bounds uniform in
$\alpha=1/n$ then cover arbitrarily large lengths. One final interpolation
in $\lambda$ extends the result from the nodes to the full interval.

The calculation uses [counts.py](../certificate/counts.py) for the conditional
laws and [low.py](../certificate/low.py) for their weights and the curvature
bound. The [scalar checks](../certificate/bounds.py) verify the trigonometric
and series constants used below. See the [low-intensity record](../records/low.txt)
and [scalar record](../records/bounds.txt).

## II.1. A lower bound with a separate term at zero

Write $q=1-p$, $u=pq$, $v=nu$, $S=\sum_{j=1}^n(2j-1)B_j$ and
$K=\sum_j B_j$, with independent Bernoulli variables of success probability
$p$. Put $P_s=\Pr(S=s)$, $\beta_k=\Pr(K=k)$ and

$$
W_k=k(k-1)+(1-\alpha)(\lambda^2-2k\lambda).
$$

The [curvature identity and projection estimate](finite-and-sparse.md) give
$\mathbb E W_K=0$ and $F\ge 3v/4+\mathbb E[W_K\log(nP_S)]$.
To control derivatives uniformly in $n$, set

$$
H_*=H_n-(1-q^n)\log(n/201),\qquad
F_*=-u^2 H_*''=F-\beta_0 W_0\log(n/201)\le F.
$$

Thus the lower bound for $F_*$ uses $\log(201\beta_0)$ at $S=0$
and $\log(nP_s)$ at every $s>0$.

Given $K=k\ge 1$, the chosen indices form a uniform $k$-subset. All possible
sums have parity $k\bmod 2$. At each such lattice site $s$ put the height
$n\Pr(S=s\mid K=k)$ on the half-open cell of width $1/n$ centered at
$s/(2n)$. Use zero height at impossible sites. The resulting density $g_k$
integrates to one and is supported on $[0,k]$, since the extreme sums are
$k^2$ and $2nk-k^2$. For $e\in\{0,1\}$ put

$$
U_e(x)=\sum_{\substack{1\le j\le n\\j\equiv e\pmod{2}}}\beta_jg_j(x).
$$

Cells of the same parity coincide, so $U_e=nP_s$ on every cell of positive
index $s\equiv e\pmod 2$. For any common constant $\gamma$ the lower bound
is therefore

$$
\begin{aligned}
F_* \ge {}& \tfrac34v+\beta_0W_0\bigl(\log(201\beta_0)-\gamma\bigr)\\
&+\sum_{k=1}^n\beta_kW_k
\int_0^k g_k(x)\bigl(\log U_{k\bmod 2}(x)-\gamma\bigr)\,dx .
\end{aligned}
\tag{II.1}
$$

Zero-density portions contribute zero. The centering constant cancels
because $\mathbb E W_K=0$. The code chooses an exact multiple of $2^{-16}$
in $[-4,0)$ for each parameter box, shared by the atom and both parities.
This narrows the interval products.

## II.2. Conditional densities at lattice centers

For this section $x=s/(2n)$ is a cell center in $[0,k]$,
$d=\min(x,k-x)$ and

$$
D_k=\prod_{i=1}^{k-1}(1-i\alpha).
$$

Here $D_k$ is the probability that $k$ independently chosen indices are
distinct. Let $f_k$ be the density of the sum of $k$ independent uniform
variables on $[0,1]$, extended by zero outside $[0,k]$. It is symmetric
about $k/2$ and nondecreasing up to that point. Indeed,
convolving with the unit interval gives the derivative
$f_{k-1}(x)-f_{k-1}(x-1)$ almost everywhere, with the required sign by
symmetry and induction. Start with the triangular density
$f_2(x)=\max(0,1-|x-1|)$. For $k\ge3$ the tables use the pointwise recursion

$$
(k-1)f_k(x)=x f_{k-1}(x)+(k-x)f_{k-1}(x-1).
$$

This follows by substituting the inclusion-exclusion formula
$f_k(x)=\sum_{j\le x}(-1)^j\binom{k}{j}(x-j)^{k-1}/(k-1)!$ for $k\ge2$.
The initial $f_1$ table includes both endpoints of $[0,1]$, so the
implementation sets $f_2(1)=1$ explicitly to avoid counting it twice.

### II.2.1. Counts from one through four

We have $g_1=1$ on the unit interval. For $k=2$ the count of ordered pairs
before removing equal indices is $nd$, so $g_2=(d-e\alpha)/(1-\alpha)$
with $e=0$ or $1$.

For $k=3,4$, first sample with replacement. In units of $1/n$ each draw is
an integer from $0$ to $n-1$ plus $1/2$. Counting compositions with the
upper bound $n-1$ gives the normalized cell height

$$
\frac{1}{(k-1)!}\sum_{0\le j\le d}(-1)^j\binom{k}{j}
\prod_{i=1}^{k-1}\bigl(d-j+(i-k/2)\alpha\bigr).
$$

Any extra term at the lower support boundary contains a zero factor.
Writing $y=d-j$, the products for $k=3,4$ are $y^2-\alpha^2/4$ and
$y^3-\alpha^2 y$. The differences from $f_k(d)$ are bounded in absolute
value by $\alpha^2$. For example, for $k=4$ the correction is
$-\alpha^2[d-4(d-1)_+]/6$ on $0\le d\le2$.

Each prescribed pair of equal indices has probability $\alpha$. Given this
collision, the corresponding continuous density is that of a sum with one
uniform variable doubled and $k-2$ ordinary uniforms. On the left half it is

$$
h_3(d)=\tfrac12\min(1,d),\qquad
h_4(d)=
\begin{cases}
d^2/4,&0\le d\le1,\\
1/2-(2-d)^2/4,&1\le d\le2 .
\end{cases}
$$

To bound the discrete error, reveal a variable with coefficient one last.
The normalized discrete height is the probability that the residual lies
in $(0,1)$, since its lattice offset is $1/(2n)$. Rounding all preceding
continuous uniforms to cell centers changes their weighted sum by at most
$(k-1)\alpha/2$. Its continuous density is at most $1/2$ thanks to the
doubled variable. The two boundary strips thus cost at most
$(k-1)\alpha\le3\alpha$ in probability.

Two distinct pair collisions have joint probability $\alpha^2$. After
imposing both, a remaining uniform index with a positive coefficient can
hit a given sum in at most one way, giving conditional height at most one.
The implementation allows two. With $m=\binom{k}{2}$, the first two
inclusion-exclusion bounds give

$$
-(1+3m)\alpha^2
\le D_k g_k(x)-f_k(d)+m\alpha h_k(d)
\le \bigl(1+3m+2\textstyle\binom m2\bigr)\alpha^2.
$$

### II.2.2. Fourier estimate for counts from five through 84

Put $A_j=1-(k-j)\alpha$, $B_j'=j\alpha$ and
$c=\sqrt{(1-k\alpha)(1+\alpha)}$. We compare the conditional heights with

$$
c^{-1} f_k\bigl(k/2+(x-k/2)/c\bigr).
$$

Use $\operatorname{sinc}(t)=\sin(t)/t$ with value one at zero. The centered
conditional characteristic function at frequency $2t$ is

$$
\Psi(t)=\mathbb E\!\left[e^{2it(S/(2n)-k/2)}\mid K=k\right]
=\prod_{j=1}^k\frac{\operatorname{sinc}(A_jt)}
                         {\operatorname{sinc}(B_j't)} .
$$

Indeed, the generating polynomial for $\sum_{\ell=1}^k(i_\ell-\ell)$
over $i_1<\cdots<i_k$ is the Gaussian binomial
$\prod_{j=1}^k(1-z^{n-k+j})/(1-z^j)$. This identity follows by separating
subsets according to whether $n$ is chosen. Taking $z=e^{2it/n}$, centering
and dividing by $\binom nk$ gives the product, with removable values taken
by continuity. Lattice inversion for $g_k$ integrates
$e^{-2it(x-k/2)}\Psi(t)/\pi$ on $[-\pi n/2,\pi n/2]$. The comparison
density uses $\operatorname{sinc}(ct)^k$ on the full real line.

**Central frequencies.** For $0\le t<\pi$ use the sine product expansion

$$
-\log\operatorname{sinc}(t)
=\sum_{m=1}^\infty \frac{\zeta(2m)}{m}(t/\pi)^{2m}.
$$

The quadratic terms agree because
$\sum_j(A_j^2-(B_j')^2)=kc^2$. For $m\ge2$,

$$
0\le\sum_j\bigl(A_j^{2m}-(B_j')^{2m}-c^{2m}\bigr)
\le k^3\alpha^2\left[
\frac{m(m-1)}6+\frac{m(k+1)(2k+1)}{6k^2}\right].
$$

For the first inequality, use $A_j\ge B_j'$ and apply Jensen's inequality
to $(A_j^2-(B_j')^2)^m$. For the second, expand the $m$th power about
the mean of $A_j^2$. Squaring is 2-Lipschitz on $[0,1]$, so the centered
sum of squares of $A_j^2$ is at most four times that of $A_j$, hence at most
$k^3\alpha^2/3$. The mean of $A_j^2$ exceeds $c^2$ by the mean of
$(B_j')^2$. Bounding the first and second derivatives by $m$ and $m(m-1)$
gives the stated upper bound.

With $w=(t/\pi)^2$, $\zeta(2m)\le\zeta(4)<1.09$ for $m\ge2$ and
$1-e^{-y}\le\min(1,y)$ for $y\ge0$, the absolute error in the characteristic
function is at most

$$
e^{-kc^2t^2/6}\min\left\{1,\,
1.09 k^3\alpha^2w^2
\left[\frac{1}{6(1-w)^2}
+\frac{(k+1)(2k+1)}{6k^2(1-w)}\right]\right\}.
$$

The function $\mathtt{spectral}$ in [counts.py](../certificate/counts.py)
uses 2,048 equal intervals in $t/\pi$. It bounds the exponential at the
left endpoint and the increasing factor at the right endpoint, using one
for the last factor at $w=1$. The worst case is $\alpha=1/201$.

**Higher frequencies.** All integrals in this paragraph use $dt/\pi$ on
the positive half-axis. Split the comparison integral at $\pi/c$. Before
that point $|\operatorname{sinc}(ct)|\le1/c-1$ for $t\ge\pi$. Afterwards
use $1/(ct)$. This gives a total of at most

$$
(1/c-1)^{k+1}+\frac{1}{\pi^kc(k-1)}.
$$

For the true conditional law, put
$d_j(t)=|\sin(jt)/(n\sin(jt/n))|$, interpreted by continuity. Expanding the
ordered distinct-index sum gives

$$
|\Psi(t)|\le D_k^{-1}
\sum_{\rho\in\mathfrak S_k}n^{\#\mathrm{cycles}(\rho)-k}
\prod_{C\in\mathrm{cycles}(\rho)} d_{|C|}(t).
$$

To see the expansion, sum over permutations with their signs, requiring
all indices on each cycle to agree. A tuple with repeated indices cancels
because its stabilizer contains a transposition. A distinct tuple survives
only for the identity. A cycle of size $j$ then produces a geometric sum of
modulus $nd_j$.

Every $d_j$ is bounded by one, and the integral of its square from $0$ to
$\pi n/2$ equals $1/2$ by cosine orthogonality. On $[\pi,\pi n/2]$,
$d_1\le0.23$ and the integral of $d_1^2$ is less than $0.06$. For the first
bound, on $[\pi,7]$ use $|\sin t|/t<0.225$ and
$\operatorname{sinc}(t/n)>0.999$. Up to $1/0.225$, the sine estimate
follows from the tangent to $\sin(t-\pi)$ at $t-\pi=1.35$.
Beyond $1/0.225$ use $|\sin t|\le1$, and beyond $7$ use
$d_1\le\pi/(2t)$. For the integral bound subtract

$$
\frac1\pi\int_0^\pi\operatorname{sinc}^2(t)\,dt>0.44
$$

from $1/2$. The first six nonzero Taylor terms of
$(1-\cos(2t))/(2t^2)$ give this lower bound, since the omitted alternating
tail starts positive with decreasing magnitudes on $[0,\pi]$.

If a permutation has $a\ge2$ fixed points, its product contributes at most
$0.06(0.23)^{a-2}$. With fewer fixed points but at least two cycles,
Cauchy-Schwarz gives $1/2$. A single cycle costs at most $n/2$.
To sum the estimates, let $T_j$ be the sum of $\alpha^{j-\#\mathrm{cycles}}$
over permutations on $j$ symbols without fixed points. Separating a two-cycle
from insertion in a longer cycle gives

$$
T_0=1,\qquad T_1=0,\qquad
T_j=(j-1)\alpha(T_{j-1}+T_{j-2}).
$$

For $a$ fixed points the weight is $\binom ka T_{k-a}$. The code includes
the $1/2$ estimate for all terms with $a\le1$, then adds
$(k-1)!\alpha^{k-2}/2$ to cover the single cycles before dividing by $D_k$.
These upper bounds are nondecreasing in $\alpha$. At $\alpha=1/201$ combine the
three integral bounds and double them for the negative half-axis.
The resulting absolute height errors are less than $0.006$ for every
$5\le k\le84$.

### II.2.3. Extending the bounds to integration cells

For $\alpha\in[a,b]$, expand each integration cell by $b/2$ on both sides
to include all possible lattice centers. Fold about $k/2$ and intersect with
$[0,k/2]$. The function $\mathtt{spline}$ tabulates the lower half of each
$f_k$ on a grid of step $1/8192$ by the nonnegative recursion above.
For $k\ge5$ the transformed argument $k/2-(k/2-d)/c$ increases with
both $d$ and $c$. Monotonicity permits outward rounding of its endpoints
to that grid, with negative arguments clamped to zero since $f_k(0)=0$.
The prefactor $1/c$ is bounded separately and the Fourier error is added
on both sides. For $k=3,4$, apply the collision bounds at the extremes of
$d,\alpha$ for each term, using the monotonicity of $f_k,h_k$. A positive
lower numerator can be divided by an upper bound for $D_k$, and a
nonpositive lower numerator simply gives a lower height bound of zero.
For $k=2$ the lower bound $(d-\alpha)/(1-\alpha)$ decreases with $\alpha$.
The additional upper bound used for $k\ge3$ is

$$
g_k(x)\le \frac{d^{k-1}}{(k-1)!\,D_k}.
$$

Indeed, drop both the distinctness condition and the upper limit on each
index. The resulting composition count has the $j=0$ product from the
small-count formula. Its factors average to $d$, so the arithmetic-geometric
mean inequality applies whenever the count is positive.

## II.3. Parameter intervals and truncation

For $0\le k\le M=84$ the continuous extension of each binomial mass is

$$
\beta_k=\frac{\lambda^k}{k!}D_k(1-\alpha\lambda)^{1/\alpha-k},
\qquad D_0=1.
$$

At $\alpha=0$ take the Poisson limit. Fix $\lambda$ and evaluate the
masses near the midpoint of $[a,b]$. For $f(t)=t/(1-\alpha t)$,
differentiation gives

$$
\partial_\alpha\log\beta_k
=\int_0^k f(t)\,dt-\sum_{j=0}^{k-1}f(j)
-\int_k^\lambda\frac{t-k}{(1-\alpha t)^2}\,dt .
$$

The difference of the first two terms is between $k/2$ and
$k/[2(1-\alpha k)]$ by $f'\ge1$ and the trapezoid bound for convex
functions. The last integral lies between $(\lambda-k)^2/2$ and
$(\lambda-k)^2/[2(1-b\max(k,\lambda))^2]$, even if $\lambda<k$.
The code exponentiates the resulting absolute derivative bound times the
larger distance to an endpoint. This gives a multiplicative enclosure for
the entire interval. The expression for $W_k$ is affine in $\alpha$.
At zero, $\log\beta_0$ decreases with $\alpha$ and $\beta_0W_0$ is positive,
so the right endpoint suffices for the logarithm in (II.1).

We use three error allowances at each node.

**Omitting large counts.** For $k\ge 32$ the binomial Chernoff estimate gives
$\beta_k\le t_k=e^{k-32}(32/k)^k$. It follows by applying the exponential
moment bound $\mathbb E e^{hK}\le \exp(32(e^h-1))$ at $h=\log(k/32)$.
For $k\ge85$, $0\le W_k\le k^2$. The integral of $g_k\log U_{k\bmod 2}$
is at least $\log(\beta_k/k)$ because $U_{k\bmod 2}\ge\beta_k g_k$
and $g_k$ has support of length at most $k$. Subtracting $\gamma<0$
only increases this lower bound. Since $y\log(k/y)$ increases for
$0<y\le1$ and $\log(k/t_k)\le k^2$, the loss is at most

$$
\sum_{k\ge85}k^4 t_k<0.00002.
$$

Conditioning on the first $k-1$ choices shows
$g_k\le n/(n-k+1)\le k$, so the omitted height in either $U_e$ is at most
$\sum_{k\ge85}k t_k<2\cdot 2^{-30}$. Both estimates use
$t_{k+1}/t_k<32/k$, which bounds the successive ratios of $k^4t_k$
by $1/2$ for $k\ge85$.

**Smoothing the logarithms.** For the remaining positive counts replace
$\log U_e$ by $\log(U_e+\epsilon)$, where $\epsilon=2^{-30}$ and $U_e$
still denotes the full mixture. Only positive coefficients can increase
the computed lower bound. For each parity their weighted density is at most
$M^2 U_e$, since $|W_k|\le M^2$ for $1\le k\le M$. Integrating
$U_e\log(1+\epsilon/U_e)\le\epsilon$ on $[0,M]$ costs at most
$\epsilon M^3$ per parity.

**Omitting the integral above 52.** For a cell extending past $52$, its
center exceeds $51.997$. The conditional center satisfies

$$
\Pr\left(\frac{S}{2n}-\frac k2\ge h\,\middle|\,K=k\right)
\le e^{-6h^2/k},\qquad h\ge0.
$$

Indeed, set $t$ purely imaginary in $\Psi$. The derivative of
$\log(\sinh t/t)$ with respect to $t^2$ is at most $1/6$ by the sine
product. Hence the log moment generating function at $2t$ is at most
$kc^2t^2/6\le kt^2/6$. Optimize at $t=6h/k$. For positive sites
$U_e\le2$ by the [point mass estimate](finite-and-sparse.md), so the
smoothed, centered logarithm has absolute value below $26$, including
empty cells. As only $k\ge53$ contribute, the total omitted amount is at most

$$
\sum_{k=53}^{84}26\cdot84^2\,t_k
\exp\!\left[-6(51.997-k/2)^2/k\right]<10^{-8}.
$$

## II.4. Numerical enclosure at the nodes

The grid covers $\alpha\in[0,1/201]$ in three groups. Adjacent intervals
share the same binary64 endpoint. The last endpoint is rounded up once
and checked against $1/201$. The value $\alpha=0$ serves only as a limit.

| Range of $201\alpha$ | Intervals | Integration cell width |
|---|---:|---:|
| $[0,1/2]$ | 40 | $1/384$ |
| $[1/2,3/4]$ | 24 | $1/384$ |
| $[3/4,1]$ | 32 | $1/512$ |

For each interval the program uses the 591 binary64 values of $j/20$ for
$50\le j\le640$. Each stored value is treated as its exact dyadic rational.
The lower bound for $v$ is $\lambda(1-b\lambda)$. To evaluate $\beta_0$
at $t$ in the interval, use

$$
\frac{\log(1-t\lambda)}{t}
=-\lambda\sum_{j\ge0}\frac{(t\lambda)^j}{j+1}.
$$

Since $t\lambda<0.16$, truncating at $j=18$ costs less than $2^{-53}$
inside the sum. The ratios
$\beta_j/\beta_{j-1}=\lambda(1-(j-1)t)/(j(1-t\lambda))$
then generate the other masses at the evaluation point.

The [interval routines](../certificate/outward.py) use the binary64
assumptions in the [overview](../README.md). Lower and upper endpoints
move outward to adjacent representable numbers after each basic operation.
Products use the four corners, division requires a positive denominator,
and long interval sums use pairwise addition with outward rounding at each
level. For $m\in[1,2]$ put $w=(m-1)/(m+1)$. The sum
$2\sum_{j=0}^{16}w^{2j+1}/(2j+1)$ has a nonnegative logarithm remainder below
$2^{-58}$. For positive exponentials the program scales to $[0,1]$, uses
a degree-18 Taylor approximation with error below $2^{-55}$ and squares
repeatedly. For scalar tail checks it uses rational degree-26 Taylor
bounds on $[0,1]$ with remainder at most $2t^{27}/27!$, followed by integer
powers or reciprocals.

Two sets of integer matrix products enclose the integrals.

1. Round density heights outwards to multiples of $1/G$, $G=2^{22}$,
   and binomial masses to multiples of $1/B$, $B=2^{29}$. For each parity
   separately, the product of the integer arrays gives mixture bounds in
   units of $1/(BG)=2^{-51}$. Add $2^{21}$ to the lower end and
   $3\cdot2^{21}$ to the upper end. These additions include $\epsilon$
   on both sides and the omitted count tail on the upper side.
2. The logarithm table checks the input range $[2^{21},2^{53})$ and uses
   the binary exponent and the first 16 fraction bits. For each mantissa
   interval, evaluate its left and right endpoints
   and round outward to multiples of $1/L$, $L=2^{16}$. Subtract the same
   $\gamma$ throughout (II.1). For a lower integral bound, multiply negative
   lower logarithms by upper densities and nonnegative lower logarithms by
   lower densities. Reverse the density choices for the upper bound.
   Divide the resulting sums by $DGL$ for cell width $1/D$. Finally use
   the four corner products with the signed interval for $\beta_k W_k$.

Both products use integer-valued binary64 inputs. The program checks that
the first absolute sum including padding is bounded by
$(1.4G)(1.3B)+3\cdot2^{21}<2^{53}$. For the second, the maximum integer
density row sum times $26L$ is checked against the same limit. The row
sums themselves fit exactly by the number of terms and the entry bounds.
Consequently all products and partial sums are exact for ordinary binary64
dot products or fused multiply-adds. Quantization is already included in
the intervals.

## II.5. Interpolation and conclusion

To interpolate $H_*''$ we need the fourth derivative bound from
[finite and sparse parameters](finite-and-sparse.md) with the logarithm
replaced by $\log(201P_0)$ at zero and $\log(nP_s)$ elsewhere. These
constants give precisely the correction to $H_n$ above, up to a constant
independent of $p$. For positive sites use $\sqrt y\log^2 y\le3$ on
$(0,2]$ to obtain

$$
\begin{aligned}
\mathbb E[\mathbf 1_{\{S>0\}}\log^2(nP_S)]
&\le3\sum_{s>0}\sqrt{P_s/n}\\
&\le 3\sqrt{\mathbb E(1+S/n)^2}\le18v.
\end{aligned}
$$

The middle inequality is Cauchy-Schwarz with
$\sum_{s\ge1}1/[n(1+s/n)^2]\le1$. The last uses $S/n\le2K$,
$\lambda\le2v$ and $v\ge1$. At zero use $q^n\le e^{-\lambda}$ and
$-n\log q\le\lambda/q$. The total second moment is at most
$18v+e^{-\lambda}(5.31+\lambda/q)^2<625$, since $q>0.84$ and
$e^{-\lambda}(5.31+\lambda/0.84)^2$ decreases on this range.
As $v>2$, the fourth derivative estimate gives

$$
|H_*^{(4)}|\le
\left(25\sqrt{24}+4\sqrt6+6+6\sqrt7+7\right)(n/u)^2
<170(n/u)^2 .
$$

The node spacing in $\lambda$ is at most $\Delta=0.050001$.
On the corresponding interval $[l,b']$ in $p$ we have
$u(b')/u(l)\le b'/l\le R=1+\Delta/2.5$. If $m$ bounds the computed
node values from below before the three allowances, then both endpoint
values of $F_*$ exceed $m-E$, where

$$
E=0.00002+10^{-8}+2\cdot84^3\,2^{-30}.
$$

Linear interpolation of $H_*''$ costs at most
$170\Delta^2/(8u(l)^2)$ because $b'-l\le\Delta/n$. Multiplying by
$u(b')^2$ and then returning to $u(p)^2$ therefore gives, for a positive
numerator,

$$
F(p)\ge F_*(p)\ge
\frac{m-E-170\Delta^2 R^2/8}{R^2}.
$$

The minimum over $96\cdot591=56{,}736$ parameter boxes is
$0.074765130319\ldots$ before the allowances. The numerator rounds down
to $0.018367618$ in units of $10^{-9}$. The final bound rounds down to
$0.017654367$, proving the claim.

The [conditional count check](../checks/conditional.py) also compares
the cell bounds with exact integer counts for selected lengths. The
uniform bounds above supply the coverage of all $n\ge201$.
For $\lambda\ge32$ and $p\le1/2$, we have
$v\ge32(1-32/201)>26.9$, where the [variance band](variance-band.md)
and [large-variance estimate](large-variance.md) take over.
