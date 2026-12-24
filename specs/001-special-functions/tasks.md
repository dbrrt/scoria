# Tasks: Core and Special Functions (First Slice)

**Input**: Design documents from `/specs/001-special-functions/`

**Tests**: required by the constitution; written and seen to fail before the kernels.

## Phase 1: Setup

- [x] T001 Create the workspace in Cargo.toml, .gitignore, crates/scoria-core and crates/scoria-special
- [x] T002 [P] Add format, lint, test, doc and minimum-version checks in .github/workflows/ci.yml

## Phase 2: Foundational

- [x] T003 Implement the sealed `Real` trait in crates/scoria-core/src/lib.rs
- [x] T004 Create the pinned generator in tools/reference/generate.py
- [x] T005 Create the CSV loader and tolerance check in crates/scoria-special/tests/common/mod.rs

## Phase 3: User Story 1 - Gamma family (P1) 🎯 MVP

- [x] T006 [US1] Generate reference data in crates/scoria-special/tests/data/ (10 functions)
- [x] T007 [P] [US1] Write reference tests in crates/scoria-special/tests/reference.rs
- [x] T008 [P] [US1] Write edge-case tests in crates/scoria-special/tests/edge_cases.rs
- [x] T009 [P] [US1] Write random-input tests in crates/scoria-special/tests/no_panic.rs
- [x] T010 [US1] Run the tests against stubs and confirm that they fail
- [x] T011 [US1] Generate coefficients in crates/scoria-special/src/coefficients.rs; add src/util.rs
- [x] T012 [US1] Implement gamma, gammaln, loggamma, gammasgn, factorial in src/gamma.rs
- [x] T013 [US1] Implement digamma, polygamma in src/digamma.rs
- [x] T014 [US1] Implement beta, betaln, binom in src/beta.rs
- [x] T015 [US1] Document every function with a runnable example, limits and SciPy differences
- [x] T016 [US1] Add benchmarks in crates/scoria-special/benches/gamma_family.rs

**Checkpoint**: gamma family complete and usable alone.

## Phase 4: User Story 2 - Error functions (P2)

- [x] T017 [US2] Set region bounds in plan.md and generate reference data for five functions
- [x] T018 [US2] Write failing reference, edge-case, round-trip and random-input tests
- [x] T019 [US2] Implement erf, erfc, erfcx in crates/scoria-special/src/erf.rs
- [x] T020 [US2] Implement erfinv, erfcinv in crates/scoria-special/src/erf.rs
- [x] T021 [US2] Add documentation and benchmarks

## Phase 5: User Story 3 - Incomplete gamma and beta (P3)

- [x] T022 [US3] Set region bounds in plan.md and generate reference data for eight functions
- [x] T023 [US3] Write failing reference, edge-case, round-trip and random-input tests
- [x] T024 [P] [US3] Implement gammainc, gammaincc in crates/scoria-special/src/incomplete_gamma.rs
- [x] T025 [P] [US3] Implement betainc, betaincc in crates/scoria-special/src/incomplete_beta.rs
- [x] T026 [US3] Implement gammaincinv, gammainccinv in crates/scoria-special/src/incomplete_gamma.rs
- [x] T027 [US3] Implement betaincinv, betainccinv in crates/scoria-special/src/incomplete_beta.rs
- [x] T028 [US3] Add documentation, benchmarks and the six distribution examples (SC-006)

## Phase 6: User Story 4 - Arrays (P4)

- [x] T029 [US4] Write failing shape, broadcasting, error and scalar-equality tests
- [x] T030 [US4] Add the shared error type to crates/scoria-core/src/error.rs
- [x] T031 [US4] Implement elementwise and broadcasting application in crates/scoria-special/src/array.rs
- [x] T032 [US4] Add documentation and benchmarks

## Phase 7: Polish

- [x] T033 Write README.md with a first example (SC-005) and the list of SciPy differences
- [x] T034 Run quickstart.md from a clean checkout

## Phase 8: SciPy comparison

- [x] T035 Add the Scoria half in crates/scoria-special/examples/scipy_comparison.rs
- [x] T036 Compare speed and accuracy with SciPy in tools/benchmark/compare.py; record RESULTS.md

## Phase 9: Speed, guided by the comparison

- [x] T037 Test integer binomials, large-parameter consistency and quadrature before the changes
- [x] T038 Evaluate all fits as interleaved polynomials in crates/scoria-special/src/util.rs
- [x] T039 Use Temme's expansion for gammainc with large a in src/incomplete_gamma.rs
- [x] T040 Speed up integer binom, gamma's recurrence and the tail integration

## Dependencies

Setup, then Foundational, then US1. US2 needs only Foundational. US3 needs US1. US4 is best last, so
that it covers every function. Tasks marked [P] touch different files.
