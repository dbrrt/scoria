# Implementation Plan: More Special Functions (Second Slice)

**Branch**: `002-more-special-functions` (suggested) | **Date**: 2026-12-24 | **Spec**: [spec.md](./spec.md)

## Summary

Extend `scoria-special` with the functions of the 25 waves in the spec, and speed up betainc for small
parameters. The approach is that of [feature 001](../001-special-functions/plan.md): original kernels
from published formulas, coefficients generated with mpmath, and mpmath reference data.

## Technical Context

Unchanged from feature 001. No dependency is added.

## Constitution Check

| Principle | Status | How |
|-----------|--------|-----|
| I. Correctness | Pass | mpmath data computed at two precisions; differences from SciPy documented |
| II. Test-first | Pass | reference data and tests before kernels; edge-case and random-input tests followed |
| III. Rust API | Pass | NaN/infinity convention; `Option` for exact integers; `Result` for quadrature |
| IV. Pure Rust | Pass | no native or new dependencies |
| V. Unsafe | Pass | `#![forbid(unsafe_code)]` stays |
| VI. Performance | Pass | figures only from [RESULTS.md](../../tools/benchmark/RESULTS.md) |

## Accuracy Regions

Targets for f64, taken from the documentation of each function. Where two bounds are given, the first
is the core region and the second the extended region. Errors are relative unless stated otherwise.

| Function | Tested accuracy |
|----------|-----------------|
| rgamma | 1e-14 for −20 < x ≤ 100; 1e-12 for −169 < x < 170 |
| poch | 1e-14 for 0.01 ≤ z ≤ 20 and 0 ≤ m ≤ 20; 1e-12 for z ≤ 1e4 and −29 ≤ m ≤ 60, and for −20 < z < 0 with integer m ≤ 15 |
| multigammaln | 1e-14 for d ≤ 10 and a − (d − 1) / 2 from 0.1 to 1e3 |
| factorial2 | 1e-14 for every n up to 300 |
| factorialk | 1e-14 for n < 160 and k ≤ 12 |
| expit | 1e-14 for \|x\| ≤ 30; 1e-12 for −700 ≤ x ≤ 40 |
| logit | 1e-14 for 0 < p < 1, including next to 1/2; 1e-12 down to 1e-300 and up to 1 − 1e-15 |
| log_expit | 1e-14 for \|x\| ≤ 30; 1e-12 for −1e4 ≤ x ≤ 700 |
| exprel | 1e-14 for \|x\| ≤ 30; 1e-12 for −1e3 ≤ x ≤ 715 |
| cosm1 | 1e-14 for \|x\| ≤ 6; 1e-12 for tiny x |
| powm1 | 1e-14 for 0.01 ≤ x ≤ 10 and \|y\| ≤ 10; 1e-12 for 1e-100 ≤ x ≤ 1e100 and \|y\| < 2.5 |
| xlogy | 1e-14 for 1e-3 ≤ y ≤ 1e3; 1e-12 for wide ranges |
| xlog1py | 1e-14 for −1 < y ≤ 10; 1e-12 for wide ranges |
| entr | 1e-14 for 1e-3 ≤ x ≤ 1e3; 1e-12 for 1e-300 ≤ x ≤ 1e300 |
| rel_entr | 1e-14 for 1e-3 ≤ x, y ≤ 1e3, including next to x = y; 1e-12 for 1e-100 ≤ x, y ≤ 1e100 |
| kl_div | as rel_entr |
| huber | 1e-14 for δ ≤ 5 and \|r\| ≤ 10 |
| pseudo_huber | 1e-14 for 0.01 ≤ δ ≤ 5 and \|r\| ≤ 10; 1e-12 for 1e-50 ≤ δ, \|r\| ≤ 1e50 |
| boxcox | 1e-14 for 0.01 ≤ x ≤ 100 and \|λ\| ≤ 3; 1e-12 for 1e-20 ≤ x ≤ 1e20 and for tiny λ |
| boxcox1p | 1e-14 for −0.99 ≤ x ≤ 10 and \|λ\| ≤ 3; 1e-12 for 1e-20 ≤ x ≤ 1e20 and for tiny λ |
| inv_boxcox | 1e-14 for −3 ≤ y ≤ 6 and \|λ\| ≤ 3 with 1 + λ y > 0.05; 1e-12 for \|y\| ≤ 20 and tiny λ |
| inv_boxcox1p | as inv_boxcox |
| ndtr | 1e-14 for \|x\| ≤ 8; 1e-12 for x ≥ −37 |
| log_ndtr | 1e-14 for −30 ≤ x ≤ 8; 1e-12 for −1e100 ≤ x ≤ 37 |
| ndtri | 1e-14 for 1e-10 ≤ p < 1; 1e-12 for p ≥ 1e-307 and up to 1 − 1e-15 |
| ndtri_exp | 1e-14 for −100 ≤ y ≤ −1e-3; 1e-12 for −1e12 ≤ y ≤ −1e-20 |
| chdtr | 1e-12 for 0.3 ≤ v ≤ 100; 1e-10 for v ≤ 1e4 |
| chdtrc | as chdtr |
| chdtri | chdtrc recovers p ≥ 1e-100 within 1e-10 |
| gdtr | 1e-12 for 0.1 ≤ a ≤ 10 and 0.3 ≤ b ≤ 100 |
| gdtrc | as gdtr |
| pdtr | 1e-12 for 0.1 ≤ m ≤ 100 |
| pdtrc | as pdtr |
| pdtri | pdtr recovers y ≥ 1e-100 within 1e-10 |
| bdtr | 1e-12 for n ≤ 200 within 5 standard deviations |
| bdtrc | as bdtr |
| bdtri | bdtr recovers y ≥ 1e-5 within 1e-10. For smaller y the result can be too close to 1 to resolve |
| nbdtr | 1e-12 for k, n ≤ 200 |
| nbdtrc | as nbdtr |
| nbdtri | nbdtr recovers y ≥ 1e-100 within 1e-10 |
| fdtr | 1e-12 for 1 ≤ dfn, dfd ≤ 100 and 0.03 ≤ x ≤ 30 |
| fdtrc | as fdtr |
| fdtri | fdtr recovers p ≥ 1e-100 within 1e-10 |
| stdtr | 1e-12 for 0.5 ≤ df ≤ 1e3 and −12 ≤ t ≤ 6; 1e-10 for t ≥ −1e5 |
| stdtrit | stdtr recovers p ≥ 1e-100 within 1e-10 |
| zeta | 1e-14 for 0 ≤ x ≤ 30; 1e-12 for −200 < x ≤ 50 |
| zetac | 1e-14 for 0 ≤ x ≤ 30; 1e-12 for −200 < x ≤ 900. For x < 1 an absolute error of that size is allowed where the result is small |
| hurwitz_zeta | 1e-14 for 1.01 ≤ x ≤ 21 and 0.1 ≤ q ≤ 100; 1e-12 for 1 + 1e-6 ≤ x ≤ 32 and 1e-3 ≤ q ≤ 1e6 |
| spence | 1e-14 for 0 < z ≤ 1e3; 1e-12 for 1e-300 ≤ z ≤ 1e300 and next to z = 1 |
| exp1 | 1e-14 for 1e-3 ≤ x ≤ 50; 1e-12 for 1e-300 ≤ x ≤ 700 |
| expi | 1e-14 for 1e-3 ≤ \|x\| ≤ 50, including next to the zero at 0.3725; 1e-12 for −700 ≤ x ≤ 715 |
| dawsn | 1e-14 for \|x\| ≤ 30; 1e-12 for 1e-300 ≤ \|x\| ≤ 1e300 |
| expn | 1e-14 for n ≤ 20 and 1e-3 ≤ x ≤ 50; 1e-12 for n ≤ 1000 and 1e-10 ≤ x ≤ 300 |
| sici | 1e-14 for 1e-3 ≤ \|x\| ≤ 60; 1e-12 for 1e-300 ≤ x ≤ 1e9. For Ci it is relative to min(1, 1 / \|x\|) next to its zeros |
| shichi | 1e-14 for 1e-3 ≤ \|x\| ≤ 50; 1e-12 for 1e-300 ≤ x ≤ 714. For Chi an absolute error of that size is allowed next to its zero |
| fresnel | 1e-14 for \|x\| ≤ 30; 1e-12 for 1e-90 ≤ x ≤ 1e7 |
| elliprc | 1e-14 for 0.01 ≤ x, \|y\| ≤ 100; 1e-12 for 1e-50 ≤ x, y ≤ 1e50 |
| elliprf | 1e-14 for 0.01 ≤ x, y, z ≤ 100, with x = 0 included; 1e-12 for 1e-50 to 1e50 |
| elliprd | as elliprf |
| elliprg | as elliprf |
| elliprj | 1e-14 for 0.01 to 100; 1e-12 for 1e-10 to 1e10 |
| agm | 1e-14 for 1e-3 ≤ a, b ≤ 1e3; 1e-12 for 1e-150 ≤ a, b ≤ 1e150 |
| ellipk | 1e-14 for −10 ≤ m < 1; 1e-12 for m ≥ −1e100 |
| ellipkm1 | 1e-14 for 1e-10 ≤ p ≤ 1; 1e-12 for p ≥ 1e-300 |
| ellipe | as ellipk |
| ellipkinc | 1e-14 for \|φ\| < π / 2 and −10 ≤ m ≤ 1; 1e-12 for \|φ\| ≤ 30 |
| ellipeinc | as ellipkinc |
| ellipj | 1e-14 for \|u\| ≤ 5 and 0 ≤ m < 1; 1e-12 for \|u\| ≤ 30. For sn and cn the error is absolute |
| j0 | 1e-14 for \|x\| ≤ 60; 1e-12 for \|x\| ≤ 1e8, relative to the amplitude √(2 / (π x)) for x ≥ 1 |
| j1 | as j0 |
| y0 | as j0, for x > 0 |
| y1 | as y0 |
| i0 | 1e-14 for \|x\| ≤ 30; 1e-12 for \|x\| ≤ 700 |
| i0e | 1e-14 for \|x\| ≤ 30; 1e-12 for \|x\| ≤ 1e100 |
| i1 | as i0 |
| i1e | as i0e |
| k0 | 1e-14 for 1e-3 ≤ x ≤ 30; 1e-12 for 1e-300 ≤ x ≤ 700 |
| k0e | 1e-14 for 1e-3 ≤ x ≤ 30; 1e-12 for 1e-300 ≤ x ≤ 1e100 |
| k1 | as k0 |
| k1e | as k0e |
| jv | 1e-13 for \|v\| ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for v ≤ 300 and x ≤ 400, and for v ≤ 50 and x ≤ 1e6. For x > \|v\| and for v < 0 it is relative to √(J² + Y²) |
| yv | as jv |
| iv | 1e-13 for 0 ≤ v ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for −5 ≤ v ≤ 300 and x ≤ 600. For v < 0 it is relative to I₋ᵥ + Kᵥ |
| ive | as iv |
| kv | 1e-13 for \|v\| ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for \|v\| ≤ 300 and x ≤ 600 |
| kve | as kv |
| spherical_jn | 1e-13 for n ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for n ≤ 200 and x ≤ 300, and for x ≥ 1e-20. For x > n it is relative to √(j² + y²) |
| spherical_yn | as spherical_jn |
| spherical_in | 1e-13 for n ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for n ≤ 200 and x ≤ 300, and for x ≥ 1e-20 |
| spherical_kn | as spherical_in |
| airy | 1e-13 for −20 ≤ x ≤ 10; 1e-11 for −1000 ≤ x ≤ 100. For x < −0.5 it is relative to √(Ai² + Bi²), or the same for derivatives |
| airye | 1e-13 for 0 ≤ x ≤ 10; 1e-11 for x ≤ 1e4 |
| eval_legendre | 1e-13 for n ≤ 30 and −1 ≤ x ≤ 3; 1e-11 for n ≤ 300 and \|x\| ≤ 1. It is relative to the larger of Pₙ(x) and Pₙ₋₁(x), since Pₙ has zeros |
| eval_hermite | 1e-13 for n ≤ 30 and \|x\| ≤ 8; 1e-11 for n ≤ 120 and \|x\| ≤ 15, relative to √(n + 1) times the larger of Hₙ(x) and Hₙ₋₁(x) |
| eval_hermitenorm | as eval_hermite |
| eval_laguerre | 1e-13 for n ≤ 30 and 0 ≤ x ≤ 60; 1e-11 for n ≤ 300 and x ≤ 100, relative to the larger of Lₙ(x) and Lₙ₋₁(x) |
| eval_genlaguerre | as eval_laguerre, for −0.4 ≤ α ≤ 5 |
| eval_gegenbauer | as eval_legendre, for −0.4 ≤ α ≤ 5 and \|x\| ≤ 1 |
| eval_jacobi | as eval_legendre, for −0.4 ≤ α, β ≤ 5 and \|x\| ≤ 1 |
| eval_chebyt | 1e-13 for n ≤ 30 and −1 ≤ x ≤ 3; 1e-11 for n ≤ 300 and \|x\| ≤ 1, relative to the larger of Tₙ(x) and Tₙ₋₁(x) |
| eval_chebyu | as eval_chebyt |
| roots_legendre | 1e-13 for nodes and 1e-11 for weights, for n ≤ 41 |
| roots_chebyt | nodes and weights to rounding error |
| roots_chebyu | nodes and weights to rounding error |
| roots_hermite | as roots_legendre. For large n the outer weights underflow to 0 |
| roots_hermitenorm | as roots_hermite |
| roots_laguerre | as roots_legendre. For large n the outer weights underflow to 0 |
| roots_genlaguerre | as roots_laguerre, for α = −0.5 and 1.5 |
| roots_gegenbauer | as roots_legendre, for α = 0.7 and 3 |
| roots_jacobi | as roots_legendre, for (α, β) = (−0.5, 0.3) and (2, 1.5) |
| lambertw | 1e-14 for \|x\| from 1e-3 to 1e3, including next to −1/e; 1e-12 from 1e-300 to 1e300 |
| owens_t | 1e-14 for \|h\| ≤ 5 and 0.01 ≤ \|a\| ≤ 10; 1e-12 for \|h\| ≤ 30 and 1e-3 ≤ \|a\| ≤ 100 |
| kolmogorov | 1e-14 for 0.1 ≤ y ≤ 3; 1e-12 for y ≤ 18 |
| kolmogi | kolmogorov recovers p ≥ 1e-100 within 1e-12 |

**Local amplitude**: the `scale` column of the reference data holds the amplitude that the error of a
function with zeros is relative to. It is never smaller than the result.

**Exact functions**: comb, perm and stirling2 are checked for equality.

**Array-only functions**: logsumexp, softmax and log_softmax have no reference data. They are checked
on special values and identities.

## Project Structure

```text
crates/scoria-special/
├── src/
│   ├── coefficients_more.rs   # generated, do not edit
│   ├── incomplete_beta.rs     # wave 1
│   ├── gamma_more.rs          # wave 2
│   ├── combinatorics.rs       # wave 3
│   ├── elementary.rs          # waves 4 and 5
│   ├── normal.rs              # wave 6
│   ├── distributions.rs       # waves 7 and 8
│   ├── zeta.rs                # waves 9 and 10
│   ├── integrals.rs           # waves 11 to 13
│   ├── elliptic.rs            # waves 14 to 16
│   ├── bessel01.rs            # waves 17 and 18
│   ├── bessel.rs              # waves 19 to 22
│   ├── orthogonal.rs          # waves 23 and 24
│   ├── misc.rs                # wave 25
│   └── array.rs               # array versions; logsumexp, softmax, log_softmax
├── tests/                     # reference_more, edge_cases_more, no_panic_more
└── benches/more_functions.rs
tools/reference/generate_more.py  # reference data and coefficients of this feature
```
