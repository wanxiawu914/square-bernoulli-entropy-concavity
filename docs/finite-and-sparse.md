# Curvature, finite lengths and sparse sums

We establish the common curvature identity and three estimates. The small
endpoint needs no numerical grid. Finite lengths use linear interpolation
of the second derivative, and the sparse regime uses rational inequalities
on intervals of $\lambda=np$.

Throughout, $0<p\le 1/2$, $q=1-p$, $u=pq$, $v=nu$, $r=1-2p$ and
$S=\sum_{j=1}^n(2j-1)B_j$ for independent $\mathrm{Bernoulli}(p)$ variables.
Write $P_s=\Pr(S=s)$. All logarithms are natural. We omit zero masses in
entropy sums. The support is fixed on $0<p<1$.

## I.1. Curvature identity

Set $K=\sum_j B_j$, $Z=K-\lambda$ and

$$
W=Z^2-rZ-v
  = K(K-1)-2(n-1)pK+n(n-1)p^2.
$$

With $\theta=\log(p/q)$, let $D=\partial_\theta=u\partial_p$ and
$\mathcal T=D^2-rD=u^2\partial_p^2$. The logarithmic $D$-derivative
of the mass of any bit string is $Z$, and $DZ=-v$. Consequently

$$
DP_s=\mathbb E[Z\mathbf 1_{\{S=s\}}],\qquad
\mathcal T P_s=\mathbb E[W\mathbf 1_{\{S=s\}}].
$$

The identity $W=2\sum_{i<j}(B_i-p)(B_j-p)$ gives $\mathbb EW=0$ and,
by orthogonality, $\mathbb EW^2=2n(n-1)u^2$. Completing the square gives
$W\ge-v-1/4$. Differentiating the entropy twice, for **any** fixed $c>0$,

$$
F=-u^2H_n''(p)=\mathbb E[W\log(cP_S)]
                   +\mathbb E\big[(\mathbb E[Z\mid S])^2\big].
\tag{I.1}
$$

Write $m^2=(4n^2-1)/3$, $\sigma^2=vm^2$, $\tau=n^2/m^2$ and
$X=(S-n^2p)/\sigma$. Since $\operatorname{Cov}(Z,S)=un^2$ and
$\operatorname{Var}(S)=\sigma^2$, projection onto $X$ gives

$$
\mathbb E\big[(\mathbb E[Z\mid S])^2\big]
\ \ge\ \mathbb E[ZX]^2=\tau v\ \ge\ 3v/4.
\tag{I.2}
$$

### I.1.1. A mass bound for positive sums

Conditionally on $K=k$ the chosen subset is uniform. For $1\le k<n$,
expose a random ordering of its first $k-1$ elements. At most one of the
remaining $n-k+1$ indices gives a prescribed sum. Applying the same argument
to the complement gives a second bound $1/(k+1)$. The smaller of these
bounds is at most $2/n$. The case $k=n$ gives only $s=n^2$, attained by
no other subset, and $np^n\le 1$. Thus $nP_s\le 2$ for $s>0$.

For very small $\lambda$ the first bound alone, now including $k=n$,
gives a sharper estimate. Using
$\binom nk/(n-k+1)=\binom{n+1}k/(n+1)$ yields

$$
nP_s\le\frac{n(1-q^{n+1}-p^{n+1})}{(n+1)q}
\le\frac{\lambda}{q},\qquad s>0.
\tag{I.3}
$$

## I.2. All lengths when $0<\lambda\le 1/16$

For $n=1$, $H_1$ is binary entropy and $F=u$. Suppose $n\ge 2$ and
take $c=n$ in (I.1). At $K=0$ we have $nq^n\ge n(1-\lambda)>1$
and $W>0$. At $K=1$ we have $W=(n-1)p(\lambda-2)<0$ and
$nP_S<1$ by (I.3). Both contributions to $\mathbb E[W\log(nP_S)]$
are nonnegative.

Let $\beta_k=\Pr(K=k)$. For $k\ge2$ the bound $W\le k(k-1)$,
the inequality $P_s\ge\beta_k\Pr(S=s\mid K=k)$ and the conditional
entropy bound $\log(2kn)$ give

$$
-\mathbb E[W\log(nP_S)]
\le\sum_{k=2}^n k(k-1)\beta_k\log(2k/\beta_k).
$$

The map $x\mapsto x\log(2k/x)$ increases on $(0,1]$ for $k\ge2$.
Use $\beta_k\le\lambda^k/k!$ and $\log(2k\,k!)\le k^2$.
The latter follows from $\log(2k)\le k$ and $\log k\le k-1$.
Extending the sum to infinity and shifting the index by two bounds it by

$$
\lambda^2 e^\lambda
\big[4+5\lambda+\lambda^2+(2+\lambda)\log(1/\lambda)\big].
$$

After division by $\lambda$, this expression increases up to $1/16$
since $\lambda\log(1/\lambda)$ increases there. Now $q\ge15/16$,
$e^{1/16}\le16/15$ and $\log 16<2.8$. Applying (I.2) gives

$$
\frac F\lambda\ge\frac{45}{64}
-\frac{4+5/16+1/256+(2+1/16)\cdot2.8}{15}
=\frac{583}{19200}>\frac3{100}.
\tag{I.4}
$$

The final rational comparison is repeated by [the driver](../verify.py).

## I.3. A derivative bound and interpolation

For an attainable $s$ set $L_j(s)=P_s^{(j)}/P_s$ with derivatives in $p$.
Each bit-string probability is a product of $n$ affine functions. Hence

$$
L_j(S)=\mathbb E\left[
j!\sum_{|I|=j}\prod_{i\in I}\frac{B_i-p}{u}
\,\middle|\, S\right].
$$

Products from distinct index sets are orthogonal. Conditional expectation
contracts the relevant norms, so

$$
\mathbb E L_j^2\le j!(n/u)^j,\qquad
\mathbb E L_1^4\le \mathbb E Z^4/u^4\le(3+1/v)(n/u)^2.
$$

Here $\mathbb E Z^4=3v^2+v(1-6u)$. Four differentiations, using
$\sum_s P_s^{(4)}=0$, give

$$
H_n^{(4)}
=\mathbb E[-L_4\log P_S-4L_1L_3-3L_2^2+6L_1^2L_2-2L_1^4].
\tag{I.5}
$$

If $\Vert\log P_S\Vert_2\le A$, Cauchy–Schwarz bounds
$|H_n^{(4)}|/(n/u)^2$ by

$$
A\sqrt{24}+4\sqrt6+6+6\sqrt{2(3+1/v)}+2(3+1/v).
\tag{I.6}
$$

For $n\le200$ the number $m_0$ of support points is at most $40001$.
The elementary tail bound
$\Pr(-\log P_S>\log m_0+y)\le e^{-y}$ for $y\ge0$ gives
$\Vert\log P_S\Vert_2\le\log m_0+\sqrt2<13$. Thus we may take
$C=128$ for $v\ge1/4$ and $C=300$ for $v\ge1/64$ in
$|H_n^{(4)}|\le C(n/u)^2$.

On $[l,b]\subset(0,1/2]$ interpolate $H_n''$ linearly. Its error is at
most $Cn^2(b-l)^2/(8u(l)^2)$. If both endpoint values of $F$ exceed
$M>0$, the interpolant is at most $-M/u(b)^2$. Consequently, writing

$$
T_{l,b}=\frac{Cn^2(b-l)^2}{8}\left(\frac{u(b)}{u(l)}\right)^2,
$$

we have, whenever $M>T_{l,b}$,

$$
F(p)\ge \left(\frac{u(l)}{u(b)}\right)^2(M-T_{l,b})
\qquad(l\le p\le b).
\tag{I.7}
$$

The last rescaling matters because the node calculation returns $F$,
whereas the interpolation error controls $H_n''$.

## I.4. The finite computation for $1\le n\le200$

[finite.py](../certificate/finite.py) uses denominator $16384$ and numerators
$1,\ldots,64,72,80,\ldots,8192$. The first node is in the range of (I.4)
for every such $n$. Adjacent endpoints satisfy $b\le2l$ and
$u(b)/u(l)\le2$. If $nb>1/16$, then $nl\ge1/32$, so $nu(l)\ge1/64$.
The program selects $C$ from the left endpoint and computes $T_{l,b}$
with rational arithmetic. Intervals with $nb\le1/16$ need no interpolation.

### I.4.1. Masses and truncated logarithms

Define $A_s=\mathbb E[K\mathbf 1_{\{S=s\}}]$,
$B_s=\mathbb E[K(K-1)\mathbf 1_{\{S=s\}}]$ and
$C_s=B_s-2(n-1)pA_s+n(n-1)p^2P_s$. A new bit leaves
$q(P_s,A_s,B_s)$ at $s$ and adds $p(P_s,A_s+P_s,B_s+2A_s)$
at the shifted site. By (I.1),

$$
F=\sum_{P_s>0}\left(C_s\log P_s+A_s^2/P_s\right)-(np)^2.
$$

Put $\eta=2^{-60}$ and $d_s=\max(P_s,\eta)$. Replacing $P_s$ by
$d_s$ **only in the logarithm and denominator** gives $F_*$. The quotient
can only decrease. Since $|C_s|\le4n^2P_s$ and
$x\log(\eta/x)\le\eta$ for $0<x\le\eta$,

$$
F\ge F_*-4n^2(n^2+1)\eta>F_*-10^{-8}.
$$

### I.4.2. Binary64 error per node

Assume the [numerical model](numerics.md) and put $\epsilon=2^{-52}$.
A basic operation has error at most $\epsilon$ times the exact magnitude
plus $2^{-1022}$. The dyadic $p,q$ are exact. The nonnegative recurrence
uses at most four operations per path per step, with exact scalar inputs.
For $Y=P_s,A_s,B_s$ this gives

$$
|\widehat Y-Y|\le 2^{-41}Y+2^{-300}.
$$

Indeed $(1+\epsilon)^{800}-1<2^{-41}$. In units of $2^{-1022}$ each
output adds at most ten units of absolute error per step and propagates
the preceding maximum by a factor of at most ten.
Thus $10^{202}2^{-1022}<2^{-300}$ suffices. The relative error in
$\widehat d_s$ is less than $2^{-40}$.

Split $\widehat d_s=2^e m$ exactly with $1\le m<2$ and $|e|\le60$.
For $z=(m-1)/(m+1)$ the program uses

$$
e\log2+2\sum_{i=0}^8\frac{z^{2i+1}}{2i+1}.
$$

The tail is at most $2(1/3)^{19}/[19(1-1/9)]<1.1\cdot10^{-10}$.
The binary64 constant for $\log 2$ is checked against a longer rational
series. The subtraction $m-1$ is exact. For nonzero $z$ the relative
error is below $3\epsilon$. Horner evaluation uses nonnegative terms.
Even counting repeated appearances of $z$, each monomial's rounding factor
lies between $(1-\epsilon)^{160}$ and $(1+\epsilon)^{160}$. Including
the exponent and input errors, the computed logarithm differs from
$\log d_s$ by less than $2\cdot10^{-10}$.

To account for cancellation, use $A_s\le nP_s$ and $B_s\le n^2P_s$
and bound the absolute errors separately. The three magnitudes defining
$C_s$ sum to at most $4n^2P_s$, with fewer than ten extra operations
per path. Thus

$$
|\widehat C_s-C_s|\le2^{-38}n^2P_s+2^{-250}.
$$

Dividing before the final multiplication gives

$$
\left|\operatorname{fl}\big(\widehat A_s(\widehat A_s/\widehat d_s)\big)
       -A_s^2/d_s\right|
\le2^{-36}n^2P_s+2^{-200}.
$$

For the latter, the relative numerator perturbation is bounded by
$(1+2^{-41})^2-1$ apart from the additive error. Use $A_s^2/d_s\le n^2P_s$
and $1/\widehat d_s\le 2^{60}$. The terms involving $2^{-300}$ cost at
most $2^{60}(2n+1)2^{-300}$ before the two arithmetic roundings.

Since $|\log d_s|<42$, the total error per summand, including the addition,
is less than $2\cdot10^{-9}n^2P_s+2^{-180}$. This sums to less than
$0.000081$. The sum of absolute computed terms is below $200n^2$.
Any grouping of at most $40001$ terms and the final subtraction of
$(np)^2$ costs less than

$$
201n^2\big[(1+2^{-52})^{40005}-1\big]+2^{-900}<0.00008.
$$

Including truncation, we may therefore use $F\ge\widehat F-0.001$.

### I.4.3. Result

The [finite record](../records/finite.txt) covers 1,080 nodes per length
and 212,209 interpolated intervals. Its minimum computed endpoint margin
$\min(\widehat F(l),\widehat F(b))-T_{l,b}$ occurs at $n=171$,
$[l,b]=[5,6]/16384$. It equals

$$
\frac{1094050045408509163442587}{19331008999066743630462976}.
$$

Subtracting $0.001$ and dividing by four as in (I.7) gives $F>0.0138$
for these intervals. The comparison uses the exact rational representation
of the binary64 value.

## I.5. Sparse sums for $n\ge201$ and $1/16\le\lambda\le5/2$

Let $W_k=k(k-1)+(1-1/n)(\lambda^2-2k\lambda)$ and
$A_k=\mathbb E[\log(nP_S)\mid K=k]$. By (I.1) and (I.2),

$$
F\ge 3v/4+\sum_{k=0}^n\beta_k W_k A_k.
$$

For $k\ge1$, all sums have parity $k$ and lie in $[k^2,k(2n-k)]$.
There are at most $k(n-k)+1\le nk$ possible sites, so
$A_k\ge\log(\beta_k/k)$. The total masses of positive odd and positive
even sites are $(1-r^n)/2$ and $(1+r^n)/2-q^n$, respectively.
Each is at most $1/2$. The conditional site bound in Section I.1 and
Jensen's inequality give, for $1\le k\le30$,

$$
A_k\le\log\!\left(\frac{n}{2(n-k+1)}\right)
\le-\log\!\left(2(1-(k-1)/201)\right)<0.
$$

On $[l,b]=[j,j+1]/1024$ for $64\le j<2560$, put
$x=b/(1-b/201)$ and $d_k=\prod_{i=0}^{k-1}(1-i/201)/k!$.
Writing $\beta_k$ in product form and using
$-z/(1-z)\le\log(1-z)\le-z$ gives

$$
\begin{aligned}
L_k=d_k l^k e^{-x}\le\beta_k&\le
B_k=\frac{b^k}{k!}\exp\!\left(-l+\frac{(kb-k(k-1)/2)_+}{201}\right),\\
W_k&\le w_k=k(k-1)+b^2-2kl+(2kl-b^2)_+/201.
\end{aligned}
$$

For $w_k\le0$ a lower bound on the summand is
$-w_k L_k\log(2(1-(k-1)/201))$. For $w_k>0$ use
$w_k B_k\log(L_k/k)$, which is negative and remains a lower bound
even if $W_k$ changes sign. At $k=0$ use
$l^2(200/201)e^{-x}(5.3-x)$ since $\log201>5.3$ and $x<5.3$.
The projection term is at least $3l(1-b/201)/4$.

For $k\ge31$, $0\le W_k\le k^2$ and $\beta_k\le3^k/k!$.
The monotonicity of $y\log(k/y)$ on $(0,1]$ bounds the total negative
contribution by $\sum_{k\ge31} k^4 3^k/k!<10^{-10}$.
The ratio of consecutive majorants is less than $1/2$.

[sparse.py](../certificate/sparse.py) bounds positive exponentials by
Taylor sums with a geometric upper tail. For logarithms it reduces the
mantissa to $[1,2)$ and keeps the positive odd powers through degree 19
in the series for $2\operatorname{atanh}z$. The sign of the binary exponent
determines which rational endpoint for $\log 2$ gives a lower bound.
All 2,496 intervals in the [sparse record](../records/sparse.txt) give
$F>0.01$. The next range starts at [the same endpoint](low-intensity.md).
