# Numerical assumptions and reproduction guide

The [theorem](../README.md) combines analytic inequalities with bounds
checked by eleven programs. The programs take their parameters from the
source files. A fresh run needs no reference output or external data.

## Choose a verification mode

Run commands from the repository root. The reference environment was
64-bit CPython 3.12.10 and NumPy 2.5.5. For a fresh run, install the pinned
dependency with `python -m pip install -r requirements.txt`.

| Command | Work performed | Effect on the records |
| --- | --- | --- |
| `python verify.py` | Recompute all eleven jobs and evaluate the combined inequalities. | Leaves the checked-in files unchanged. |
| `python verify.py --records` | Check the manifest, read the eleven text records and evaluate the combined inequalities using only the standard library. | Read only. Skips all grids and sample computations. |
| `python verify.py --write-records` | Recompute all jobs and evaluate the combined inequalities. | After success, replace the eleven records and the manifest, then read them back for verification. |

Each fresh job runs in a separate Python process. The default is one worker.
Add `--jobs 2`, `--jobs 3` or `--jobs 4` to either fresh mode for parallel
execution, at the cost of additional memory. The driver sets the OpenBLAS,
MKL and OpenMP thread counts to one per process. To inspect a single job,
run its module directly, for example `python -m certificate.sparse`.
The short regression suite runs with `python -m unittest discover -s tests -v`.

[verify.py](../verify.py) checks coverage and recombines the reported margins
using rational arithmetic. It checks the overlap of the parameter ranges,
agreement on the density error bound, the finite interpolation allowance, the
variance strips and the rounded saddle-point columns. A fresh run is
judged by these bounds. Minor differences in printed digits can occur
across environments.

[SHA256SUMS](../records/SHA256SUMS) covers the driver, the dependency pin,
the Python files in `certificate/` and `checks/`, and the eleven records.
The hashes use UTF-8 text with LF line endings. This detects a mismatch
between a checkout and its saved evidence. It cannot establish the
mathematical validity or provenance of that evidence.

## What each job checks

Write $\lambda=np$, $v=np(1-p)$ and $F=-p^2(1-p)^2 H_n''(p)$.
The [endpoint range](finite-and-sparse.md) has an analytic proof.
The driver checks its final rational bound $F/\lambda\ge583/19200$.

| Source | Scope | Record |
| --- | --- | --- |
| [finite](../certificate/finite.py) | Propagate the mass and two factorial moments for 200 lengths. Use 1,080 nodes per length and check 212,209 interpolation intervals. | [finite.txt](../records/finite.txt) |
| [sparse](../certificate/sparse.py) | Bound the signed contributions on 2,496 rational intervals for $1/16\le\lambda\le5/2$. | [sparse.txt](../records/sparse.txt) |
| [low](../certificate/low.py) | Combine parity-specific conditional distributions for 96 intervals in $1/n$ and 591 values of $\lambda$, giving 56,736 boxes. | [low.txt](../records/low.txt) |
| [bounds](../certificate/bounds.py) | Check the moment, frequency, quadrature, interpolation and tail estimates used in the two middle ranges. | [bounds.txt](../records/bounds.txt) |
| [band](../certificate/band.py) | Enclose the Fourier residual at 10,768,191 nodes and extend it to 8,847,360 cells for $26.9\le v\le128$. | [band.txt](../records/band.txt) |
| [saddle](../certificate/saddle.py) | Bound the tilted expansion for $v\ge128$ using 16,384 Taylor rectangles and six bias ranges. | [saddle.txt](../records/saddle.txt) |
| [algebra](../certificate/algebra.py) | Check the three formal cancellations, cumulants of orders 2 through 64 and the zero-atom estimate. | [algebra.txt](../records/algebra.txt) |
| [discs](../checks/discs.py) | Rebuild the reference polynomial and bound the real parts on the three complex discs by rational Bernstein coefficients. | [discs.txt](../records/discs.txt) |

The remaining three jobs test selected cases against exact counts.

- [integer_points](../checks/integer_points.py) counts subsets by size and
  sum of their odd weights. It encloses $F$ at [17 rational parameter pairs](../records/integer_points.txt)
  using integer mass derivatives and fixed-point logarithms.
- [conditional](../checks/conditional.py) compares those counts with the
  conditional density bounds for $1\le k\le84$ at eight lengths. The
  [record](../records/conditional.txt) covers 9,591,762 sites, including
  unreachable ones, and 20,442,240 cell intersections. Seven parameter
  values per length also test the binomial masses and signed coefficients.
- [band_points](../checks/band_points.py) multiplies integer generating
  functions for $(n,p)=(201,32/201),(201,1/2),(256,1/8),(512,1/2)$.
  It checks the Fourier enclosures at [208,984 positive-index sites](../records/band_points.txt)
  within ten standard deviations.

The first two sampling jobs share a subset counter. The third computes
masses by a separate method. All three check finite samples. Continuous
coverage still relies on the analytic arguments and interval calculations.

## Arithmetic model

- The sparse, algebra and disc calculations use exact integers and rational
  numbers. The saddle-point bounds also use directed fixed-point intervals
  with spacing $2^{-80}$. The integer point check uses spacing $2^{-88}$ for
  logarithms.
- The floating-point calculations assume IEEE 754 binary64 arithmetic with
  round-to-nearest, ties to even, gradual underflow, correctly rounded basic
  operations and square roots, exact exponent decomposition and correct
  adjacent values. Runtime checks probe these properties.
- The [finite proof](finite-and-sparse.md) budgets truncation and roundoff
  explicitly. The [low-intensity](low-intensity.md) and
  [variance-band](variance-band.md) calculations use
  [outward-rounded intervals](../certificate/outward.py), bounded series
  and explicit remainders for transcendental functions.
- Matrix products use ordinary binary64 dot products or fused multiply-adds.
  The programs bound the sum of absolute integer products below $2^{53}$
  in each batch, so all partial sums are exact. Reduced-precision matrix
  arithmetic and flushing subnormal numbers to zero fall outside this model.

See the [audit notes](audit.md) for the corrections and the limits of review.
