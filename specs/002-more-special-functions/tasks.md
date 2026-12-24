# Tasks: More Special Functions (Second Slice)

**Input**: Design documents from `/specs/002-more-special-functions/`

Each wave covers reference data, tests, kernels, documentation with examples, and array versions.

## Preparation

- [x] T101 Select the waves in spec.md
- [x] T102 Create tools/reference/generate_more.py and `check_scaled` in tests/common/mod.rs
- [x] T103 Add `Error::InvalidArgument` in crates/scoria-core/src/error.rs

## Waves

- [x] T104 Wave 1: Speed of betainc and betaincc for small parameters
- [x] T105 Wave 2: rgamma, poch, multigammaln
- [x] T106 Wave 3: comb, perm, stirling2 (exact); factorial2, factorialk
- [x] T107 Wave 4: expit, logit, log_expit, exprel, cosm1, powm1, xlogy, xlog1py
- [x] T108 Wave 5: entr, rel_entr, kl_div, huber, pseudo_huber, boxcox, boxcox1p, inv_boxcox, inv_boxcox1p
- [x] T109 Wave 6: ndtr, log_ndtr, ndtri, ndtri_exp
- [x] T110 Wave 7: chdtr, chdtrc, chdtri, gdtr, gdtrc, pdtr, pdtrc, pdtri
- [x] T111 Wave 8: bdtr, bdtrc, bdtri, nbdtr, nbdtrc, nbdtri, fdtr, fdtrc, fdtri, stdtr, stdtrit
- [x] T112 Wave 9: zeta, zetac, hurwitz_zeta*
- [x] T113 Wave 10: spence
- [x] T114 Wave 11: exp1, expi, expn
- [x] T115 Wave 12: sici, shichi
- [x] T116 Wave 13: dawsn, fresnel
- [x] T117 Wave 14: elliprc, elliprf, elliprd, elliprg, elliprj
- [x] T118 Wave 15: ellipk, ellipkm1, ellipe, ellipkinc, ellipeinc
- [x] T119 Wave 16: ellipj, agm
- [x] T120 Wave 17: j0, j1, y0, y1
- [x] T121 Wave 18: i0, i0e, i1, i1e, k0, k0e, k1, k1e
- [x] T122 Wave 19: jv, yv
- [x] T123 Wave 20: iv, ive, kv, kve
- [x] T124 Wave 21: spherical_jn, spherical_yn, spherical_in, spherical_kn
- [x] T125 Wave 22: airy, airye
- [x] T126 Wave 23: eval_legendre, eval_chebyt, eval_chebyu, eval_hermite, eval_hermitenorm, eval_laguerre, eval_genlaguerre, eval_gegenbauer, eval_jacobi
- [x] T127 Wave 24: roots_legendre, roots_chebyt, roots_chebyu, roots_hermite, roots_hermitenorm, roots_laguerre, roots_genlaguerre, roots_gegenbauer, roots_jacobi
- [x] T128 Wave 25: lambertw (real branches), owens_t, kolmogorov, kolmogi, logsumexp, softmax, log_softmax

## Polish

- [x] T129 Edge-case and random-input tests in tests/edge_cases_more.rs and tests/no_panic_more.rs
- [x] T130 Benchmarks in benches/more_functions.rs and tools/benchmark/compare.py; update RESULTS.md
- [x] T131 Write plan.md and research.md; update README.md
- [x] T132 Faster kernels for the functions furthest behind SciPy (Bessel, Airy, elliptic, gamma, incomplete functions and their inverses, Owen's T, orthogonal polynomials); update RESULTS.md
- [x] T133 Fix wrong results found by comparing old and new kernels on random inputs: stdtr for df above 1e17, betainc where x^a underflows, airy and airye for huge x, kve and ellipe near the largest f64
- [x] T134 Second round of faster kernels: stdtrit and the beta inverses, ndtri_exp, expit, log_expit, xlog1py, orthogonal polynomials
- [x] T136 Landen step for ellipk and ellipe; two integration panels instead of three for incomplete functions with large parameters
- [ ] T135 Rerun tools/benchmark/compare.py on an idle machine; update RESULTS.md and the README's benchmark section
