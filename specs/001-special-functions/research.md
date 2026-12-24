# Research: Core and Special Functions

## Kernel provenance
- **Decision**: write kernels from published formulas (NIST DLMF chapters 5 and 25) and generate our
  own polynomial coefficients with mpmath: Chebyshev series, converted to powers for speed.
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
- **binom**: a factorial table up to n = 170, rounded to the exact integer below 1e14; then exact
  integer arithmetic while it fits, then products; beta for real k.

## Error functions
- **erf**: Chebyshev fit in x^2 below 1. **erfcx**: fits on dyadic intervals, then in 1/x^2.
  **erfc**: erfcx times exp(-x^2), with x split so that x^2 is not rounded.
- **Inverses**: direct fits, in sqrt(-ln q) for the tails. No iteration is needed.

## Incomplete functions
- **Small and moderate parameters**: series and continued fractions (DLMF 8.7, 8.9, 8.11, 8.17;
  Didonato and Morris 1992, eq. 9, implemented from the paper's formula).
- **Parameters from 100 up**: Gauss-Legendre integration of the tail outwards from x. The cost is
  fixed, while the series need about sqrt(a) terms. Two panels, split at 0.4 of the range,
  are as accurate as sixteen.
- **gammainc with a from 100 up, near the mean**: Temme's uniform expansion (DLMF 8.12), adopted
  after the SciPy benchmark showed integration to be about 5 times slower than SciPy.
- **Tiny a**: the complement has its own formula with the leading 1 removed, because 1 - P loses it.
- **Inverses**: bracketed Halley steps on the logarithm of the smaller tail. The second derivative
  costs nothing extra, because the density's logarithmic slope is known.
- **Alternatives**: a uniform expansion for betainc too. Its coefficients depend on a / b as well,
  so tables would be much larger; integration is within a factor of two of SciPy.

## Arrays
- **Decision**: a separate `array` module with the scalar names, on `ndarray` 0.17's `ArrayRef`.
- **Alternatives**: one generic function for scalars and arrays (harder to read in errors and docs);
  an extension trait (does not fit functions of several arrays).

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
