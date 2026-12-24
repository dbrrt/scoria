# Research: More Special Functions

The formulas are cited in the documentation of each function. This file records the choices.

## Faster incomplete beta (wave 1)
- **Decision**: a finite sum when one parameter is an integer up to 30, a power series for x up to
  0.7 with parameters below 100, and the continued fraction elsewhere.
- **Rationale**: the sum needs no beta function and the series terms are all positive and cheaper
  than a step of the fraction. No target of feature 001 was loosened.

## Reference data
- **Decision**: compute each value with 60 and with 100 digits and require agreement to 1e-20.
- **Rationale**: the first version, with 60 digits only, recorded some wrong values where the formula
  cancelled. `mp.quad` and `mp.zeta` also have absolute errors that matter for tiny results, so
  Owen's T keeps its small factor outside the integral and Hurwitz zeta has its own summation.

## Algorithms
- **Distributions**: incomplete gamma and beta functions. The F and t distributions pass odds instead
  of a probability, so that no digits are lost near 1.
- **Elliptic integrals**: Carlson's duplication; incomplete Legendre forms are written in terms of
  it. Complete ones take one Landen step, after which a short fit covers -15 <= m <= 15/16 without a
  logarithm. Beyond that, fits have the logarithm at m = 1 split off.
- **Bessel functions of order 0 and 1**: Chebyshev fits, of modulus terms for large x.
- **Bessel functions of real order**: series, recurrences, Hankel and uniform expansions by region.
  The Wronskians are tested across the borders of the regions.
- **K for 2 <= x < 25**: the trapezoidal rule with nodes from the generator, so that a node costs one
  exponential.
- **Spherical functions below order 20**: recurrence from elementary functions, or the power series.
- **Airy functions**: Chebyshev fits; for large |x|, of the slowly varying factors only.
- **Continued fractions**: forward recurrence of the convergents with rescaling, which replaces the
  two divisions per term of the modified Lentz method.
- **Power series**: one division per term. Carrying a common denominator avoids the divisions but was
  slower, since the divisions overlap in the processor while the longer recurrence cannot.
- **Quadrature**: Sturm bisection and Newton iteration, which needs no eigenvalue solver.
- **Alternatives**: GSL was not consulted because it is GPL.

- **Inverse incomplete beta**: the beta function is computed once per inverse, not once per step.
  stdtrit starts from the expansion around the normal quantile (Abramowitz and Stegun 26.7.5).
- **ln(1 + x)**: a logarithm with a first-order correction for the rounding of 1 + x, because the
  platform's `ln_1p` took about twice as long.
- **Orthogonal polynomials up to degree 1000**: no overflow check per step. Overflow shows in the
  last value, and only then does the slower rescaling run.

## Known slow spots
The largest remaining gap to SciPy is kl_div, at about half its speed, followed by stdtrit, beta and
betainc with large parameters. SciPy's kl_div is a plain formula that loses digits for x close to y,
so part of that gap is the price of accuracy.

The Bessel benchmark also has order 2.3, because Hankel's expansion ends after a few terms at
half-integer orders such as 2.5.

## Differences from SciPy (observed in 1.18.1)
- Bessel functions return their limits at infinity, where SciPy returns NaN for several.
- iv of a negative non-integer order at 0 gives the signed limit; yv of a negative half-integer order
  at 0 gives 0 for orders such as -3/2, where the function is a multiple of J.
- jv and yv return NaN for orders beyond 1e5 where neither the series nor the Hankel expansion applies.
- spherical_kn returns NaN for x < 0.
- stdtrit(df, 0) is -infinity; SciPy returns +infinity.
- kl_div with an infinite argument is infinity, spence(infinity) is -infinity, and pdtri(k, 1) is 0;
  SciPy returns NaN.
- rgamma(-infinity) is NaN; SciPy returns 0.
- elliprj returns NaN for p < 0, where SciPy returns the principal value; elliprc(x, 0) and elliprj
  with p = 0 are infinity, where SciPy returns NaN.
- ellipkinc at the f64 closest to pi/2 with m = 1 is finite, because that number is below pi/2.
- lambertw is real: NaN where the result is complex. At the f64 closest to -1/e it returns about -1.
- Orthogonal polynomials take a non-negative integer degree; eval_gegenbauer(0, 0, x) is 1.
- Hurwitz zeta is `hurwitz_zeta(x, q)`; SciPy uses `zeta(x, q)`.
- comb, perm and stirling2 are always exact and return `None` when the result exceeds u128.
- logsumexp, softmax and log_softmax reduce over all elements and have no axis or weights.
