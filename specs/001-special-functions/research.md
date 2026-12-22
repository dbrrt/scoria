# Research: Core and Special Functions

## Kernel provenance
- **Decision**: write kernels from published formulas (NIST DLMF chapters 5 and 25) and generate our
  own Chebyshev coefficients with mpmath.
- **Rationale**: the code stays free of third-party notices, and it was written before the MIT
  license was chosen.
- **Alternatives**: port Cephes/Boost/SciPy xsf (allowed where the license is compatible, with attribution).

## Gamma family algorithms
- **gamma**: Chebyshev fit on [1, 2] with recurrence for |x| < 20; Stirling series above;
  reflection below. Integers use an exact table.
- **gammaln**: fit of `lgamma(x) / ((x-1)(x-2))`, so relative accuracy survives the zeros at 1 and 2.
- **digamma**: fit of `psi(x) / (x - root)` on [1, 2], recurrence, then an asymptotic series.
- **polygamma**: Hurwitz zeta by Euler-Maclaurin summation; negative x by a finite sum or by
  splitting the two-sided sum.
- **beta/betaln**: gamma quotient corrected for the rounding of a + b; Stirling form for large
  arguments, which avoids cancelling large logarithms.
- **binom**: exact integer arithmetic while it fits, then products; beta for real k.

## Single precision
- **Decision**: evaluate in f64 and round to f32.
- **Alternatives**: separate f32 kernels (faster, but twice the code to validate; revisit with
  benchmarks).

## Differences from SciPy (observed in 1.18.1)
- factorial takes an unsigned integer, so negative input cannot be expressed.
- beta at a pole returns +infinity for every sign combination; SciPy returns -infinity for some, such
  as beta(-1, -1).
- gammaln(-infinity) returns NaN; SciPy returns -infinity.
- polygamma(n, -infinity) returns NaN because no limit exists; SciPy returns infinity.
- polygamma stays finite for large orders where SciPy returns NaN, such as polygamma(200, 100).
- binom with infinite k returns NaN; SciPy returns 0 for k = -infinity.
- polygamma has a fixed order per call, not an array of orders.

## Minimum Rust version
- **Decision**: 1.96, because it is the oldest version tested. It can be lowered once CI covers an
  older toolchain.
