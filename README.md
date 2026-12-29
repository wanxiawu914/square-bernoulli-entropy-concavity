# Entropy concavity for the square sequence

**Wanxia Wu · Review draft · 29 December 2026**

This repository addresses the case $a_n=n^2+1$ of
[Neunhäuserer's Conjecture 3.1](https://arxiv.org/abs/2609.05546v2).
It gives a uniform curvature bound for every $n\ge1$ and a common
Bernoulli parameter. The general conjecture remains open.

[Read the proof (PDF)](docs/square-entropy-proof.pdf) ·
[LaTeX source](docs/square-entropy-proof.tex) ·
[Reproduce the computations](docs/numerics.md) ·
[Review the corrections](docs/audit.md)

**AI disclosure.** Generative AI was used to develop the mathematical
arguments, write the verification programs and prepare the manuscript.
The computations have been rerun. The proof still needs independent
expert review and has not been formally verified.

## Theorem

Let $B_1,\dots,B_n$ be independent Bernoulli variables with success probability
$p$. Define

$$
S_n=\sum_{j=1}^n (2j-1)B_j,\qquad
H_n(p)=-\sum_s\Pr(S_n=s)\log\Pr(S_n=s).
$$

Use natural logarithms and the convention $0\log 0=0$. Under the
[arithmetic assumptions](docs/numerics.md), for every $n\ge1$ and $0<p<1$,

$$
\boxed{-p(1-p)H_n''(p)>\frac{3}{100}.}
$$

Consequently $H_n$ is strictly concave on $[0,1]$. Its unique maximum is
at $p=1/2$. Writing $h(p)=-p\log p-(1-p)\log(1-p)$, we also have

$$
H_n(1/2)-H_n(p)\ge \frac{3}{100}\big(\log 2-h(p)\big)
\ge\frac{3}{50}(p-1/2)^2.
$$

**Relation to the overlap construction.** Set $a_0=1$ for convenience.
The shifts are $a_j-a_{j-1}=2j-1$ and their sum is $n^2$. The probability
vector has $n^2+1$ entries, including any zero entries. Assigning $p$ to the
opposite embedding reflects the vector by $s\mapsto n^2-s$, preserving its
entropy. This gives the square case singled out in
[MathOverflow question 514729](https://mathoverflow.net/questions/514729).

For arbitrary positive weights and a common parameter, [Amir](https://mathoverflow.net/a/515134)
treats up to three summands. [Shmalo's preprint](https://doi.org/10.5281/zenodo.24517501)
reports strict concavity for four, five and six summands. The proof here
covers all lengths for the odd weights $2j-1$ independently of those results.

## How the proof fits together

Complementing every bit gives $H_n(p)=H_n(1-p)$. Work on $0<p\le1/2$.
Put $q=1-p$, $u=pq$, $\lambda=np$, $v=nu$, $r=1-2p$ and
$F=-u^2H_n''(p)$. The main identity is

$$
F=\mathbb E[W\log P_{S_n}]
 +\mathbb E\big[(\mathbb E[Z\mid S_n])^2\big],
$$

where $P_s=\Pr(S_n=s)$, $Z=\sum_jB_j-\lambda$ and $W=Z^2-rZ-v$.
Projecting $Z$ onto the centered sum bounds the second term from below.
We control the logarithm by different estimates in six overlapping ranges.

| Range | Lower bound | Proof | Computation |
|---|---:|---|---|
| All $n$, $0<\lambda\le1/16$ | $F>0.03\lambda$ | [Endpoint estimate](docs/finite-and-sparse.md) | Analytic |
| $1\le n\le200$, $\lambda>1/16$ | $F>0.0138$ | [Finite interpolation](docs/finite-and-sparse.md) | [212,209 intervals](records/finite.txt) |
| $n\ge201$, $1/16\le\lambda\le5/2$ | $F>0.01$ | [Sparse sums](docs/finite-and-sparse.md) | [2,496 intervals](records/sparse.txt) |
| $n\ge201$, $5/2\le\lambda\le32$ | $F>0.01765$ | [Conditional distributions](docs/low-intensity.md) | [56,736 boxes](records/low.txt) |
| $n\ge201$, $26.9\le v\le128$ | $F>0.07056$ | [Fourier inversion](docs/variance-band.md) | [8,847,360 cells](records/band.txt) |
| $v\ge128$ | $F>0.060$ | [Exponential tilting](docs/large-variance.md) | [Six bias ranges](records/saddle.txt) |

For $n\ge201$ and $32\le\lambda\le n/2$, monotonicity gives
$v=\lambda(1-\lambda/n)\ge32(1-32/201)>26.9$. Thus the last two rows
cover every length left after the first four.

In the endpoint range $F/u>0.03\,n/q\ge0.03$. Elsewhere $F>0.01$
and $u\le1/4$, so $F/u>0.04$. This proves the curvature bound. The
function $H_n-0.03h$ is strictly concave on $(0,1)$ and symmetric about
$1/2$. Continuity extends the maximum inequality to both endpoints.
Integrating $-h''(p)=1/u\ge4$ gives the quadratic estimate above.

## Reproduce the checks

Run these commands from the repository root. The recorded computations
used 64-bit CPython 3.12.10 and NumPy 2.5.5.

```sh
python -m pip install -r requirements.txt
python verify.py
```

The default run recomputes all eleven jobs in separate Python processes
and leaves the reference records unchanged. For a parallel run use
`python verify.py --jobs 3`. The reference run took about 14 minutes with
three workers. Parallel execution uses extra memory. All computations run locally.

To check the stored evidence in seconds with only the standard library, run

```sh
python verify.py --records
```

This checks the source and output hashes, reported coverage, error budgets,
and final rational inequalities. It skips the numerical grids. To run the
short regression tests use `python -m unittest discover -s tests -v`.

## What to review

- [Numerical assumptions and reproduction guide](docs/numerics.md) maps
  each verifier to its inputs and explains the independent sample checks.
- [Corrections and audit scope](docs/audit.md) explains the interpolation
  remainder, the sparse arithmetic correction and the formal cancellations.
- [Source and output hashes](records/SHA256SUMS) tie the saved evidence
  to the code in this checkout.

## Manuscript and references

The [LaTeX source](docs/square-entropy-proof.tex) is self-contained.
To rebuild the paper, run `xelatex square-entropy-proof.tex` twice in
`docs/` or use `tectonic square-entropy-proof.tex` with a standard TeX bundle.
Building the PDF is independent of the numerical checks.

1. Jörg Neunhäuserer, [*Recursive overlap Bernoulli distributions and an
   entropy concavity conjecture*](https://arxiv.org/abs/2609.05546v2),
   arXiv:2609.05546v2 (2026), Conjecture 3.1.
2. Jörg Neunhäuserer, [*A recursive overlap construction of finite
   Bernoulli-sum laws and an entropy-concavity conjecture*](https://mathoverflow.net/questions/514729),
   MathOverflow, question 514729 (28 August 2026).
3. Amir, [answer to question 514729](https://mathoverflow.net/a/515134),
   MathOverflow (11 September 2026). The answer gives the weighted-sum
   formulation of the recursive construction.
4. Erwan Hillion and Oliver Johnson, [*A proof of the Shepp–Olkin entropy
   concavity conjecture*](https://doi.org/10.3150/16-BEJ860),
   *Bernoulli* **23** (4B), 3638–3649 (2017). Their theorem concerns
   unweighted sums with independently varying success probabilities.
5. Yitzchak Shmalo, [*Entropy concavity for four, five and six positively
   weighted Bernoulli summands*](https://doi.org/10.5281/zenodo.24517501),
   Zenodo preprint, version 1 (25 November 2026).
