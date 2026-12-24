# Feature Specification: More Special Functions (Second Slice)

**Feature Branch**: `002-more-special-functions` (suggested; not created yet)

**Created**: 2026-12-24

**Status**: Implemented; the choice of waves awaits review

**Input**: User description: "Continue implementation of the next 25 waves." The user gave no list of
waves. The selection below was made from what [feature 001](../001-special-functions/spec.md) deferred
and from the largest speed gap that its benchmark left open.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - Statistics building blocks (Priority: P1)

A developer computes probabilities and quantiles of the common distributions by name, without knowing
which incomplete function they map to, and evaluates logistic, entropy and transformation functions
without losing digits.

**Independent Test**: Compare every function in waves 1 to 8 and 25 with its reference dataset.

**Acceptance Scenarios**:

1. **Given** x = -40, **When** log_ndtr is evaluated, **Then** the result is finite and accurate,
   although ndtr underflows.
2. **Given** n = 100 and k = 50, **When** comb is evaluated, **Then** the integer result is exact.

### User Story 2 - Classical integrals and Bessel functions (Priority: P2)

A developer working on physics or engineering problems evaluates zeta, exponential, trigonometric,
Fresnel and elliptic integrals, and Bessel and Airy functions of real order and argument.

**Independent Test**: Compare every function in waves 9 to 22 with its reference dataset.

**Acceptance Scenarios**:

1. **Given** x = 1e6, **When** j0 is evaluated, **Then** the absolute error is far below the
   amplitude of the oscillation.
2. **Given** v = 50 and x = 1, **When** kv and iv are evaluated, **Then** both keep relative accuracy.

### User Story 3 - Orthogonal polynomials and Gaussian quadrature (Priority: P3)

A developer evaluates orthogonal polynomials and obtains nodes and weights to integrate a function.

**Independent Test**: Compare polynomials, nodes and weights with reference values, and check that a
rule of n points integrates polynomials of degree 2n - 1.

### Edge Cases

- NaN input gives NaN. Arguments outside the domain give NaN, and poles give an infinity.
- Functions that SciPy extends to real degree (orthogonal polynomials) take an integer degree here.
- Where evaluation would need an unbounded number of steps, the function returns NaN and documents it.
- Integer functions return `None` when the exact result does not fit.
- A quadrature rule with invalid parameters or no points is an error.

## Requirements *(mandatory)*

### Functions in Scope

One row per wave. Names follow SciPy unless marked with an asterisk.

| Wave | Functions |
|------|-----------|
| 1 | Speed of betainc and betaincc for small parameters |
| 2 | rgamma, poch, multigammaln |
| 3 | comb, perm, stirling2 (exact); factorial2, factorialk |
| 4 | expit, logit, log_expit, exprel, cosm1, powm1, xlogy, xlog1py |
| 5 | entr, rel_entr, kl_div, huber, pseudo_huber, boxcox, boxcox1p, inv_boxcox, inv_boxcox1p |
| 6 | ndtr, log_ndtr, ndtri, ndtri_exp |
| 7 | chdtr, chdtrc, chdtri, gdtr, gdtrc, pdtr, pdtrc, pdtri |
| 8 | bdtr, bdtrc, bdtri, nbdtr, nbdtrc, nbdtri, fdtr, fdtrc, fdtri, stdtr, stdtrit |
| 9 | zeta, zetac, hurwitz_zeta* |
| 10 | spence |
| 11 | exp1, expi, expn |
| 12 | sici, shichi |
| 13 | dawsn, fresnel |
| 14 | elliprc, elliprf, elliprd, elliprg, elliprj |
| 15 | ellipk, ellipkm1, ellipe, ellipkinc, ellipeinc |
| 16 | ellipj, agm |
| 17 | j0, j1, y0, y1 |
| 18 | i0, i0e, i1, i1e, k0, k0e, k1, k1e |
| 19 | jv, yv |
| 20 | iv, ive, kv, kve |
| 21 | spherical_jn, spherical_yn, spherical_in, spherical_kn |
| 22 | airy, airye |
| 23 | eval_legendre, eval_chebyt, eval_chebyu, eval_hermite, eval_hermitenorm, eval_laguerre, eval_genlaguerre, eval_gegenbauer, eval_jacobi |
| 24 | roots_legendre, roots_chebyt, roots_chebyu, roots_hermite, roots_hermitenorm, roots_laguerre, roots_genlaguerre, roots_gegenbauer, roots_jacobi |
| 25 | lambertw (real branches), owens_t, kolmogorov, kolmogi, logsumexp, softmax, log_softmax |

### Functional Requirements

Requirements FR-001 to FR-007 and FR-011 to FR-014 of feature 001 apply, with these additions:

- **FR-101**: Functions with several results MUST return them as a tuple, in SciPy's order.
- **FR-102**: Quadrature rules MUST return `Result` with the shared error type.
- **FR-103**: Accuracy near zeros of an oscillating function is judged against its local amplitude,
  which the reference data records, not against an absolute error of any size.
- **FR-104**: Wave 1 MUST NOT loosen any accuracy target of feature 001.

### Accuracy Targets

Maximum error relative to the result, or to the local amplitude under FR-103, for f64. The regions are
in [plan.md](./plan.md#accuracy-regions). f32 results MUST be within 1e-6 under the same rule.

| Waves | Core | Extended |
|-------|------|----------|
| 2 to 6, 9 to 18, 25 | 1e-14 | 1e-12 |
| 7, 8 | 1e-12 | 1e-10 |
| 19 to 22 | 1e-13 | 1e-11 |
| 23 | 1e-13 | 1e-11 |
| 24 | 1e-13 for nodes | 1e-11 for weights |

Where a quantile is ill-conditioned, it passes if the forward function recovers the probability.

### Out of Scope

Complex arguments; hypergeometric, Struve, Kelvin, Mathieu, parabolic cylinder and spheroidal
functions; zeros of Bessel functions; real degree for orthogonal polynomials; Smirnov and Tukey
distributions; Voigt profile.

## Success Criteria *(mandatory)*

- **SC-101**: Every function in scope is available, documented with a runnable example, and usable on
  arrays where it takes real arguments.
- **SC-102**: Every reference point meets its target.
- **SC-103**: Random inputs, including non-finite values, cause no panics and no calls that fail to
  finish.
- **SC-104**: betainc with a = 2 and b = 5 is measurably faster than before in the same benchmark.

## Assumptions

- mpmath 1.4.1 decides correctness, and SciPy 1.18.1 guides names, argument order and special values.
- The choice and order of waves are proposals and can change without affecting finished waves.
