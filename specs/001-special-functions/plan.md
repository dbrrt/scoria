# Implementation Plan: Core and Special Functions (First Slice)

**Branch**: `001-special-functions` | **Date**: 2026-12-22 | **Spec**: [spec.md](./spec.md)

## Summary

Provide 23 real special functions for f64 and f32, on scalars and `ndarray` arrays. Kernels are
original code written from published formulas, using approximation coefficients that this repository
generates with mpmath. Correctness is judged against checked-in mpmath reference data.

## Technical Context

**Language/Version**: Rust, edition 2024, minimum version 1.96 (the oldest toolchain tested so far)

**Primary Dependencies**: none for scalar kernels; `ndarray` 0.17 is added with the array story (US4)

**Storage**: reference data as CSV files in the repository

**Testing**: `cargo test` against the CSV files, edge-case tests, and seeded random-input tests

**Target Platform**: any target with the Rust standard library; developed on x86_64 Linux

**Project Type**: library (Cargo workspace)

**Performance Goals**: none claimed; criterion benchmarks record a baseline

**Constraints**: default build needs only a Rust toolchain; no `unsafe`

**Scale/Scope**: 23 functions, at least 200 reference points each

## Constitution Check

| Principle | Status | How |
|-----------|--------|-----|
| I. Correctness | Pass | mpmath data, bounds below, documented limits |
| II. Test-first | Pass | data and tests are created before kernels; the first run must fail |
| III. Rust API | Pass | generic scalar functions; NaN/infinity convention; `Result` for arrays |
| IV. Pure Rust | Pass | no native dependencies |
| V. Unsafe | Pass | `#![forbid(unsafe_code)]` in both crates |
| VI. Performance | Pass | benchmarks only, no claims |

Re-checked after design: no violations.

## Accuracy Regions

These bounds complete the Accuracy Targets in the spec. Targets apply to f64.

| Functions | Core region | Extended region |
|-----------|-------------|-----------------|
| gamma | -20 < x <= 100 | -170 < x < 171.6 and tiny x |
| gammaln, loggamma, digamma | 0.01 <= x <= 1e6 | 1e-300 <= x <= 1e15; also -100 < x < 0 (not loggamma) |
| polygamma | n <= 10, 0.01 <= x <= 1e3 | n <= 100, 1e-2 <= x <= 1e6; n <= 5, -30 < x < 0 |
| beta | 0.01 <= a, b <= 20 | 1e-10 <= a, b <= 500; non-integers in (-20, 20) |
| betaln | 0.01 <= a, b <= 1e3 | 1e-10 <= a, b <= 1e10 |
| factorial | n <= 170 | overflow above 170 |
| binom | integers 0 <= k <= n <= 100; real n in (0, 20) with integer k <= 20 | integers n <= 1000; real 0 < k < n <= 500 |
| Error functions, incomplete functions | set when US2 and US3 start | set when US2 and US3 start |

**Zeros**: gammaln, loggamma, digamma, polygamma and betaln change sign. For these, a point where the
expected magnitude is below 1 also passes if its absolute error is within the target. No other
function gets this allowance.

## Project Structure

```text
Cargo.toml                     # workspace, shared lints and metadata
crates/
├── scoria-core/                # Real trait; shared Error type arrives with US4
└── scoria-special/
    ├── src/
    │   ├── lib.rs
    │   ├── coefficients.rs    # generated, do not edit
    │   ├── util.rs            # Chebyshev evaluation, sin(pi x), Stirling correction
    │   ├── gamma.rs           # gamma, gammaln, loggamma, gammasgn, factorial
    │   ├── digamma.rs         # digamma, polygamma
    │   └── beta.rs            # beta, betaln, binom
    ├── tests/                 # reference, edge-case and random-input tests
    │   └── data/*.csv         # generated reference data
    └── benches/
tools/reference/generate.py    # pinned uv script producing data and coefficients
.github/workflows/ci.yml
```

**Structure Decision**: two crates. `scoria-core` is separate because every later submodule needs the
same float abstraction and error type.

## Delivery Waves

1. Setup, core and gamma family (US1)
2. Error functions (US2)
3. Incomplete gamma and beta (US3)
4. Arrays (US4), then remaining polish
