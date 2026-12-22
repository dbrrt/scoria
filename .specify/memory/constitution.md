<!--
Sync Impact Report (temporary; remove before committing)
- Version change: template → 1.0.0 → 1.0.1 (project renamed from SciRs to Scoria; no effect on rules)
- Modified principles: none (initial adoption)
- Added sections: Core Principles I–VI, Technical Constraints, Development Workflow, Governance
- Removed sections: none
- Not stated by the user, added in drafting: provenance/licensing rule, MSRV rule, CI gates
- Follow-up TODOs: none
-->
# Scoria Constitution

Scoria is a Rust library that provides the functionality of SciPy to Rust programs.

## Core Principles

### I. Numerical Correctness First

- Every public numerical function MUST be tested against reference values from SciPy or from an
  arbitrary-precision source such as mpmath.
- Every such test MUST state its tolerance explicitly (relative, absolute or ULP) and the input
  region it covers. Loosening a tolerance MUST be justified in the change that does it.
- Tests MUST cover domain boundaries, poles, branch cuts, very large and very small arguments, and
  NaN, infinite and signed-zero inputs wherever they apply.
- Where SciPy and the high-precision reference disagree, the high-precision reference wins, and the
  difference MUST be documented.
- Known accuracy limits MUST appear in the function's documentation.

Rationale: a fast or elegant routine that returns wrong digits is worse than none.

### II. Test-First (NON-NEGOTIABLE)

- Reference data and failing tests MUST exist before the implementation they cover.
- Each bug fix MUST start with a test that reproduces the bug.
- Reference data MUST be checked in with the script and tool versions that generated it, so that
  the test suite runs without Python installed.

Rationale: writing expected values first prevents tests that only confirm what the code does.

### III. Idiomatic, Typed Rust API

- Array-valued APIs MUST use `ndarray` types.
- Fallible operations MUST return `Result` with a typed error. Invalid caller input MUST NOT panic.
- Elementwise mathematical functions MAY return NaN or infinity as IEEE 754 results instead of
  `Result`; each function MUST document which convention it follows.
- Names SHOULD follow SciPy so that users can find them. Signatures MUST follow Rust conventions
  when the two conflict.
- Every public item MUST have documentation; every public function MUST have a runnable example.

Rationale: users come for SciPy's functionality, but they write and maintain Rust.

### IV. Pure Rust by Default

- The default feature set MUST build with only a Rust toolchain: no C or Fortran compiler and no
  system libraries.
- Native backends such as OpenBLAS or LAPACK MUST be optional, off by default, and pass the same
  tests as the pure Rust implementation.

Rationale: simple builds and cross-compilation are a main reason to choose Scoria.

### V. Justified Unsafe

- Safe Rust is the default. Crates that need no `unsafe` MUST declare `#![forbid(unsafe_code)]`.
- Each `unsafe` block MUST carry a `// SAFETY:` comment stating the invariants it relies on.
- `unsafe` added for speed MUST come with a benchmark showing the gain over the safe version.

Rationale: memory safety is lost if exceptions accumulate without a recorded reason.

### VI. Measured Performance

- Every performance claim in documentation, commits or reviews MUST cite a reproducible benchmark
  in the repository.
- Optimizations MUST NOT reduce accuracy below the tolerances set under Principle I.

Rationale: unmeasured optimization adds complexity without a known benefit.

## Technical Constraints

- **Scope**: the public API is Rust-only. Python bindings are deferred; they MUST live in a separate
  crate when added, and core crates MUST NOT depend on Python.
- **Dependencies**: each new runtime dependency MUST be justified in the feature's plan.
- **Toolchain**: the minimum supported Rust version MUST be declared in the Cargo manifest and
  tested in CI.
- **Provenance**: code ported from another project MUST have a license compatible with Scoria and
  keep the required attribution. Code MUST NOT be ported from GPL sources such as GSL. The source
  of each algorithm (paper, book or project) MUST be cited in the code.

## Development Workflow

- Each SciPy submodule gets its own specification. Large submodules MAY be split across several.
- Work proceeds through specify, clarify (when needed), plan, tasks and implement.
- A specification MUST list the functions in scope, those deferred, and the accuracy targets.
- A change is mergeable only when formatting, lints with warnings denied, all tests and the
  documentation build pass with default features.

## Governance

- This constitution takes precedence over other project practices.
- Amendments MUST be made by a change to this file that states the reason and the effect on existing
  code and specifications.
- Versioning is semantic: MAJOR for removing or redefining a principle, MINOR for adding a principle
  or materially expanding guidance, PATCH for clarifications.
- Every plan MUST include a constitution check, and every review MUST verify compliance. Deviations
  MUST be recorded in the plan with the simpler alternative that was rejected and why.

**Version**: 1.0.1 | **Ratified**: 2026-12-22 | **Last Amended**: 2026-12-22
