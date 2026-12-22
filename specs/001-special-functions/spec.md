# Feature Specification: Core and Special Functions (First Slice)

**Feature Branch**: `001-special-functions` (suggested; not created yet)

**Created**: 2026-12-22

**Status**: Draft

**Input**: User description: "Scoria core plus special functions, modelled on scipy.special. First slice: gamma family, error functions, and regularized incomplete gamma/beta with their inverses, which stats needs. Real f64 (and f32) scalars plus elementwise ndarray application. Rust-only, pure Rust by default. Bessel, elliptic, orthogonal polynomials, complex arguments and others deferred to later specs. Accuracy validated against SciPy and mpmath with explicit tolerances."

## User Scenarios & Testing *(mandatory)*

Users are Rust developers doing numerical work, including the authors of later Scoria modules.

### User Story 1 - Evaluate gamma-family functions (Priority: P1)

A developer calls gamma, log-gamma, digamma, beta and related functions on single values and gets
results they can trust without checking them in Python.

**Why this priority**: These functions are useful alone, and the incomplete functions and most
probability distributions are built on them. This story also establishes the shared core and the
reference-data process.

**Independent Test**: Evaluate each gamma-family function over its reference dataset and compare
with the tolerances in the Accuracy Targets table.

**Acceptance Scenarios**:

1. **Given** x = 0.5, **When** gamma is evaluated, **Then** the result is 1.772453850905516 within
   tolerance.
2. **Given** x = 1000, where gamma overflows, **When** gammaln is evaluated, **Then** the result is
   5905.220423209181 within tolerance.
3. **Given** x = -0.5, **When** gammaln and gammasgn are evaluated, **Then** they return
   1.2655121234846454 within tolerance and -1, so the signed value can be recovered.
4. **Given** a = b = 1000, where beta underflows, **When** betaln is evaluated, **Then** the result
   is -1388.482601635902 within tolerance.

---

### User Story 2 - Evaluate error functions and inverses (Priority: P2)

A developer computes normal-distribution probabilities and quantiles, including far into the tails.

**Why this priority**: The normal distribution depends on these functions, and tail accuracy is lost
if users must compute `1 - erf(x)` themselves.

**Independent Test**: Evaluate the five functions over their reference datasets, including tail
values, and compare with the tolerances.

**Acceptance Scenarios**:

1. **Given** x = 10, **When** erfc is evaluated, **Then** the result is 2.0884875837625448e-45
   within relative tolerance, not zero.
2. **Given** x = 50, where erfc underflows, **When** erfcx is evaluated, **Then** the result is
   0.011281536265323772 within tolerance.
3. **Given** p = 1e-300, **When** erfcinv is evaluated, **Then** the result is finite and applying
   erfc to it recovers p within the round-trip tolerance.

---

### User Story 3 - Evaluate incomplete gamma and beta functions and inverses (Priority: P3)

A developer building statistical distributions computes cumulative probabilities, survival
probabilities and quantiles for the gamma, chi-squared, beta, Student t, F and binomial families.

**Why this priority**: This unlocks the future `stats` module. It is the hardest part numerically
and builds on Story 1.

**Independent Test**: Evaluate the eight functions over their reference datasets and check that each
inverse recovers its input.

**Acceptance Scenarios**:

1. **Given** a = 1 and x = 50, **When** the upper incomplete gamma is evaluated, **Then** the result
   is 1.928749847963918e-22 within relative tolerance, not zero.
2. **Given** a = 2, b = 3, x = 0.5, **When** the incomplete beta and its complement are evaluated,
   **Then** the results are 0.6875 and 0.3125 within tolerance.
3. **Given** a = 2 and p = 0.5, **When** the inverse lower incomplete gamma is evaluated, **Then**
   the result is 1.6783469900166612 within tolerance.

---

### User Story 4 - Apply functions to arrays (Priority: P4)

A developer applies any function in this feature to a whole array, or combines arrays and scalars for
functions with several arguments, without writing loops.

**Why this priority**: Array use is central to SciPy, but it adds convenience on top of scalar
functions that already have value.

**Independent Test**: Apply every function to arrays of several shapes and compare each element with
the scalar result.

**Acceptance Scenarios**:

1. **Given** an array of any shape, **When** a one-argument function is applied, **Then** the result
   has the same shape and each element equals the scalar result exactly.
2. **Given** arguments of shapes (3, 1) and (4), **When** a two-argument function is applied,
   **Then** the result has shape (3, 4) under standard broadcasting rules.
3. **Given** arguments of shapes (3) and (4), **When** a two-argument function is applied, **Then**
   the caller receives an error naming both shapes, and the program does not panic.

### Edge Cases

Unless a row says otherwise, behavior was observed in SciPy 1.18.1 and is adopted here.

| Case | Required result |
|------|-----------------|
| Any NaN argument | NaN |
| gamma(+0), gamma(-0) | +infinity, -infinity |
| gamma at a negative integer | NaN |
| gammaln at zero or a negative integer | +infinity |
| gammasgn at a negative integer | NaN |
| real loggamma at any x < 0 | NaN (the real part is available from gammaln) |
| digamma(+0), digamma(-0), digamma at a negative integer | -infinity, +infinity, NaN |
| gamma(172), factorial(171) | +infinity (overflow in f64) |
| erfinv(-1), erfinv(1), erfinv outside [-1, 1] | -infinity, +infinity, NaN |
| erfcinv(0), erfcinv(2), erfcinv outside [0, 2] | +infinity, -infinity, NaN |
| gammainc(0, x) for x > 0; gammainc(0, 0) | 1; NaN |
| Incomplete gamma with a < 0 or x < 0 | NaN |
| Incomplete beta with a < 0, b < 0 or x outside [0, 1] | NaN |
| betainc(0, b, x) and betainc(a, 0, x), with a, b > 0 and 0 < x < 1 | 1 and 0 |
| gammaincinv(a, 0), gammaincinv(a, 1), for a > 0 | 0, +infinity |
| Inverse functions with probability outside [0, 1] | NaN |
| Empty array | Empty array of the broadcast shape |

## Requirements *(mandatory)*

### Functions in Scope

| Group | Functions (SciPy names) |
|-------|-------------------------|
| Gamma family | gamma, gammaln, loggamma (real), gammasgn, digamma (psi), polygamma, beta, betaln, factorial, binom |
| Error functions | erf, erfc, erfcx, erfinv, erfcinv |
| Incomplete gamma | gammainc, gammaincc, gammaincinv, gammainccinv |
| Incomplete beta | betainc, betaincc, betaincinv, betainccinv |

`gammasgn` was added to the original request because gammaln alone loses the sign of gamma for
negative arguments.

### Functional Requirements

- **FR-001**: The library MUST provide every function in the table above for real arguments in both
  double (f64) and single (f32) precision.
- **FR-002**: Every function MUST meet the Accuracy Targets below.
- **FR-003**: Complementary functions (erfc, gammaincc, betaincc and their inverses) MUST keep
  relative accuracy where the result is small, rather than being computed as one minus the other.
- **FR-004**: Scalar functions MUST signal domain errors, poles and overflow through NaN and signed
  infinity as listed in Edge Cases. They MUST NOT panic for any input.
- **FR-005**: Every function MUST be applicable elementwise to arrays of any dimension, and functions
  with several real arguments MUST support standard broadcasting between arrays and scalars.
- **FR-006**: Incompatible array shapes MUST produce a typed error that identifies the shapes.
- **FR-007**: Array results MUST be identical to the scalar results for the same inputs.
- **FR-008**: The polygamma order and the factorial argument MUST be non-negative integers, with
  negative values rejected at compile time. (SciPy instead returns 0 for the factorial of a negative
  number.)
- **FR-009**: binom MUST accept real arguments, as SciPy's `binom` does.
- **FR-010**: The core MUST provide the shared error type and floating-point abstraction that later
  Scoria modules will reuse, and nothing that this feature does not use.
- **FR-011**: Reference datasets MUST be stored in the repository with the script and tool versions
  that produced them. Running the tests MUST NOT require Python or network access.
- **FR-012**: Each function's documentation MUST give its definition, domain, special values, tested
  accuracy, algorithm source and a runnable example.
- **FR-013**: Any deliberate difference from SciPy MUST be listed in the documentation.
- **FR-014**: The repository MUST include benchmarks for each function group.

### Accuracy Targets

These are initial targets for f64, as maximum relative error against high-precision reference values.
The exact bounds of the core and extended regions are in the Accuracy Regions section of
[plan.md](./plan.md); those for US2 and US3 are set before each story starts.

| Functions | Core region | Extended region |
|-----------|-------------|-----------------|
| gamma, gammaln, loggamma, digamma, beta, betaln, factorial, binom | 1e-14 | 1e-12 |
| polygamma | 1e-13 | 1e-11 |
| erf, erfc, erfcx, erfinv, erfcinv | 1e-14 | 1e-13 |
| gammainc, gammaincc, betainc, betaincc | 1e-12 | 1e-10 |
| gammaincinv, gammainccinv, betaincinv, betainccinv | 1e-11 | 1e-9 |

- Near a zero of the function that is not at the origin (such as gammaln near 1 and 2, or digamma
  near 1.4616), an absolute error equal to the listed value is accepted instead.
- Where an inverse is ill-conditioned, it passes if applying the forward function recovers the
  probability within the listed value.
- f32 results MUST have relative error of at most 1e-6, with the same two exceptions.
- Results in the subnormal range are exempt from relative targets but MUST have the correct sign.
- gammasgn MUST be exact.

### Out of Scope

Deferred to later specifications: complex arguments; Bessel, Airy, elliptic, hypergeometric and zeta
functions as public functions; orthogonal polynomials; exact integer factorials and combinations;
double and k-factorials; multivariate gamma; Python bindings; native backends; GPU and explicit
parallel execution.

### Key Entities

- **Special function**: a named mathematical function with a domain, special values, accuracy target
  and algorithm source.
- **Reference dataset**: input points and high-precision expected values for one function, with
  region, tolerance and origin.
- **Error**: the typed description of a failed array operation, such as incompatible shapes.

## Success Criteria *(mandatory)*

### Measurable Outcomes

- **SC-001**: All 23 functions in scope are available, documented and usable on both single values and
  arrays.
- **SC-002**: 100% of reference points meet the accuracy targets, with at least 200 points per
  function covering core, extended and boundary regions.
- **SC-003**: Every case in the Edge Cases table has a passing test.
- **SC-004**: At least 1 million randomly generated inputs per function, including non-finite values,
  cause no panics and no calls that fail to finish.
- **SC-005**: A new user can add the library and compute a first correct result in under 5 minutes
  using only the documentation, with no system libraries to install.
- **SC-006**: Chi-squared, Student t, F, beta, binomial and normal cumulative probabilities can be
  computed using only functions from this feature, shown by a worked example for each.

## Assumptions

- High-precision values from mpmath decide correctness. SciPy is the guide for names, conventions and
  special values.
- SciPy 1.18.1 and mpmath 1.4.1 are the initial reference versions.
- The accuracy targets are drafting estimates, not measured results. The plan may tighten them;
  loosening one requires a recorded justification.
- Speed parity with SciPy is not a goal of this slice. Benchmarks establish a baseline.
- Exact public naming (for example `digamma` with or without a `psi` alias) is settled in the plan.
- The project license is MIT. Code ported from another project must have a compatible license and keep
  its notices.
