//! Special values of feature 002, observed in SciPy 1.18.1 unless a comment says
//! otherwise.

use ndarray::array;
use scoria_core::Error;
use scoria_special::array as arrays;
use scoria_special::*;

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;

#[track_caller]
fn same(got: f64, expected: f64) {
    let equal = (got.is_nan() && expected.is_nan()) || got == expected;
    assert!(equal, "got {got:?}, expected {expected:?}");
}

#[track_caller]
fn close(got: f64, expected: f64) {
    assert!((got - expected).abs() <= 1e-14 * expected.abs(), "got {got:?}, expected {expected:?}");
}

/// Checks a table of arguments and expected values.
macro_rules! table {
    ($($name:ident($($a:expr),*) = $expected:expr;)*) => {$(
        let got: f64 = $name($($a),*);
        let expected: f64 = $expected;
        assert!(
            (got.is_nan() && expected.is_nan()) || got == expected,
            "{} = {got:?}, expected {expected:?}", stringify!($name($($a),*))
        );
    )*};
}

#[test]
fn nan_propagates() {
    for f in [
        rgamma, expit, logit, log_expit, exprel, cosm1, entr, ndtr, log_ndtr, ndtri, ndtri_exp,
        zeta, zetac, spence, exp1, expi, dawsn, ellipk, ellipkm1, ellipe, j0, j1, y0, y1, i0, i0e,
        i1, i1e, k0, k0e, k1, k1e, kolmogorov, kolmogi,
    ] {
        same(f(NAN), NAN);
    }
    for f in [
        poch,
        powm1,
        xlogy,
        xlog1py,
        rel_entr,
        kl_div,
        huber,
        pseudo_huber,
        boxcox,
        boxcox1p,
        inv_boxcox,
        inv_boxcox1p,
        chdtr,
        chdtrc,
        chdtri,
        pdtr,
        pdtrc,
        pdtri,
        stdtr,
        stdtrit,
        hurwitz_zeta,
        elliprc,
        ellipkinc,
        ellipeinc,
        agm,
        jv,
        yv,
        iv,
        ive,
        kv,
        kve,
        owens_t,
    ] {
        for x in [-1.5, 0.0, 0.5, 1.0, 2.0, INF, NAN] {
            same(f(NAN, x), NAN);
            same(f(x, NAN), NAN);
        }
    }
    for f in [
        gdtr, gdtrc, bdtr, bdtrc, bdtri, nbdtr, nbdtrc, nbdtri, fdtr, fdtrc, fdtri, elliprf,
        elliprd, elliprg,
    ] {
        for x in [0.0, 0.5, 1.0, 3.0] {
            same(f(NAN, x, x), NAN);
            same(f(x, NAN, x), NAN);
            same(f(x, x, NAN), NAN);
        }
    }
    for n in [0, 1, 2, 9] {
        for f in [
            expn,
            spherical_jn,
            spherical_yn,
            spherical_in,
            spherical_kn,
            eval_chebyt,
            eval_chebyu,
            eval_legendre,
            eval_hermite,
            eval_hermitenorm,
            eval_laguerre,
        ] {
            same(f(n, NAN), NAN);
        }
    }
    same(elliprj(1.0, 1.0, 1.0, NAN), NAN);
    same(eval_jacobi(2, NAN, 0.0, 0.5), NAN);
    same(lambertw(NAN, 0), NAN);
    same(multigammaln(NAN, 2), NAN);
    assert!(airy(NAN).0.is_nan() && ellipj(NAN, 0.5).0.is_nan() && sici(NAN).1.is_nan());
    assert!(fresnel(NAN).0.is_nan() && shichi(NAN).0.is_nan());
}

#[test]
fn gamma_and_combinatorics() {
    table! {
        rgamma(0.0) = 0.0; rgamma(-1.0) = 0.0; rgamma(INF) = 0.0; rgamma(200.0) = 0.0;
        poch(1.0, 0.0) = 1.0; poch(0.0, 0.0) = 1.0; poch(0.0, 2.0) = 0.0; poch(-3.0, 2.0) = 6.0;
        poch(-3.0, 5.0) = 0.0; poch(5.0, -2.0) = 1.0 / 12.0; poch(2.0, -2.0) = INF;
        poch(INF, 1.0) = INF; poch(5.0, INF) = INF;
        multigammaln(0.5, 2) = NAN;
        factorial2(0) = 1.0; factorial2(1) = 1.0;
        factorial2(301) = INF; factorialk(0, 3) = 1.0; factorialk(5, 0) = NAN;
        factorialk(4_000_000_000, 1) = INF;
    }
    assert_eq!((comb(5, 7), perm(5, 7), stirling2(0, 0)), (Some(0), Some(0), Some(1)));
    assert_eq!((comb(u64::MAX, 1), perm(u64::MAX, 3)), (Some(u64::MAX.into()), None));
    assert_eq!(comb(130, 65), Some(95_067_625_827_960_698_145_584_333_020_095_113_100));
    // For d = n - k = 1 the Stirling number is the binomial C(n, 2).
    assert_eq!(stirling2(1_000_000_007, 1_000_000_006), comb(1_000_000_007, 2));
    assert_eq!((stirling2(500, 250), stirling2(7, 0)), (None, Some(0)));
    // The recurrence S(n, k) = k S(n - 1, k) + S(n - 1, k - 1), wherever it fits.
    let mut row = vec![Some(1_u128)];
    for n in 1..=70_u64 {
        let next = (0..=n as usize).map(|k| {
            let stay = row.get(k).copied().unwrap_or(Some(0))?.checked_mul(k as u128)?;
            let new = if k == 0 { 0 } else { row[k - 1]? };
            stay.checked_add(new)
        });
        row = next.collect();
        for (k, &expected) in row.iter().enumerate() {
            assert_eq!(stirling2(n, k as u64), expected, "S({n}, {k})");
        }
    }
}

#[test]
fn elementary_functions() {
    table! {
        expit(INF) = 1.0; expit(-INF) = 0.0; logit(0.0) = -INF; logit(1.0) = INF; logit(-1.0) = NAN;
        logit(2.0) = NAN; log_expit(INF) = 0.0; log_expit(-INF) = -INF;
        exprel(0.0) = 1.0; exprel(INF) = INF; exprel(-INF) = 0.0;
        powm1(0.0, 0.0) = 0.0; powm1(0.0, -1.0) = INF; powm1(-2.0, 3.0) = -9.0;
        powm1(-2.0, 0.5) = NAN; powm1(INF, 1.0) = INF; powm1(0.0, 2.0) = -1.0;
        xlogy(0.0, 0.0) = 0.0; xlogy(0.0, INF) = 0.0; xlogy(0.0, -1.0) = 0.0; xlogy(1.0, 0.0) = -INF;
        xlog1py(0.0, -1.0) = 0.0; xlog1py(1.0, -1.0) = -INF;
        entr(0.0) = 0.0; entr(-1.0) = -INF; entr(INF) = -INF;
        rel_entr(0.0, 1.0) = 0.0; rel_entr(0.0, 0.0) = 0.0; rel_entr(1.0, 0.0) = INF;
        rel_entr(-1.0, 1.0) = INF; rel_entr(INF, 1.0) = INF; rel_entr(1.0, INF) = -INF;
        kl_div(0.0, 1.0) = 1.0; kl_div(0.0, 0.0) = 0.0; kl_div(1.0, 0.0) = INF;
        kl_div(-1.0, 1.0) = INF;
        // The limit, where SciPy returns NaN.
        kl_div(1.0, INF) = INF; kl_div(INF, 1.0) = INF;
        huber(-1.0, 1.0) = INF; huber(1.0, INF) = INF; huber(0.0, 1.0) = 0.0;
        pseudo_huber(-1.0, 1.0) = INF; pseudo_huber(0.0, 1.0) = 0.0; pseudo_huber(1.0, INF) = INF;
        boxcox(0.0, 1.0) = -1.0; boxcox(0.0, 0.0) = -INF; boxcox(0.0, -1.0) = -INF;
        boxcox(-1.0, 1.0) = NAN; boxcox(INF, 1.0) = INF; boxcox(INF, -1.0) = 1.0;
        boxcox1p(-1.0, 1.0) = -1.0; boxcox1p(-2.0, 1.0) = NAN;
        inv_boxcox(-2.0, 1.0) = NAN; inv_boxcox(INF, 1.0) = INF; inv_boxcox(1.0, 0.0) = 1.0_f64.exp();
    }
}

#[test]
fn distributions() {
    table! {
        ndtr(INF) = 1.0; ndtr(-INF) = 0.0; log_ndtr(INF) = 0.0; log_ndtr(-INF) = -INF;
        ndtri(0.0) = -INF; ndtri(1.0) = INF; ndtri(-1.0) = NAN; ndtri(2.0) = NAN;
        ndtri_exp(0.0) = INF; ndtri_exp(-INF) = -INF; ndtri_exp(1.0) = NAN;
        chdtr(1.0, -1.0) = NAN; chdtr(0.0, 1.0) = 1.0; chdtr(-1.0, 1.0) = NAN;
        chdtrc(0.0, 1.0) = 0.0; chdtri(1.0, 0.0) = INF; chdtri(1.0, 1.0) = 0.0;
        chdtri(1.0, 2.0) = NAN; gdtr(1.0, 1.0, -1.0) = NAN; gdtr(-1.0, 1.0, 1.0) = NAN;
        pdtr(-1.0, 1.0) = NAN; pdtr(1.0, -1.0) = NAN; pdtr(1.5, 2.0) = pdtr(1.0, 2.0);
        pdtr(1.0, 0.0) = 1.0; pdtr(INF, 1.0) = 1.0; pdtrc(1.0, 0.0) = 0.0;
        // SciPy returns NaN for the second of these.
        pdtri(1.0, 0.0) = INF; pdtri(1.0, 1.0) = 0.0; pdtri(-1.0, 0.5) = NAN;
        bdtr(-1.0, 5.0, 0.5) = NAN; bdtr(5.0, 5.0, 0.5) = 1.0; bdtr(6.0, 5.0, 0.5) = NAN;
        bdtr(2.7, 5.0, 0.5) = bdtr(2.0, 5.0, 0.5); bdtr(0.0, 5.0, 0.0) = 1.0;
        bdtr(0.0, 5.0, 1.0) = 0.0; bdtrc(-1.0, 5.0, 0.5) = 1.0; bdtrc(5.0, 5.0, 0.5) = 0.0;
        bdtrc(6.0, 5.0, 0.5) = NAN; bdtri(2.0, 5.0, 0.0) = 1.0; bdtri(2.0, 5.0, 1.0) = 0.0;
        bdtri(5.0, 5.0, 0.5) = NAN; bdtri(-1.0, 5.0, 0.5) = NAN;
        nbdtr(-1.0, 5.0, 0.5) = NAN; nbdtrc(-1.0, 5.0, 0.5) = NAN;
        fdtr(1.0, 1.0, 0.0) = 0.0; fdtr(1.0, 1.0, -1.0) = NAN; fdtr(1.0, 1.0, INF) = 1.0;
        fdtr(0.0, 1.0, 1.0) = NAN; fdtri(1.0, 1.0, 0.0) = 0.0; fdtri(1.0, 1.0, 1.0) = INF;
        fdtri(1.0, 1.0, 2.0) = NAN;
        stdtr(1.0, INF) = 1.0; stdtr(1.0, -INF) = 0.0; stdtr(0.0, 1.0) = NAN;
        stdtr(INF, 1.0) = ndtr(1.0); stdtr(-1.0, 1.0) = NAN; stdtr(1.0, 0.0) = 0.5;
        // SciPy returns +inf here, although the quantile of 0 is -inf.
        stdtrit(1.0, 0.0) = -INF;
        stdtrit(1.0, 1.0) = INF; stdtrit(INF, 0.3) = ndtri(0.3); stdtrit(0.0, 0.3) = NAN;
        stdtrit(1.0, 2.0) = NAN; stdtrit(3.0, 0.5) = 0.0;
        owens_t(1.0, INF) = 0.5 * ndtr(-1.0); owens_t(INF, 1.0) = 0.0; owens_t(0.0, INF) = 0.25;
        owens_t(1.0, 0.0) = 0.0; owens_t(-1.0, 1.0) = owens_t(1.0, 1.0);
        owens_t(1.0, -1.0) = -owens_t(1.0, 1.0);
        kolmogorov(0.0) = 1.0; kolmogorov(-1.0) = 1.0; kolmogorov(INF) = 0.0;
        kolmogi(0.0) = INF; kolmogi(1.0) = 0.0; kolmogi(2.0) = NAN;
    }
}

#[test]
fn zeta_and_integrals() {
    table! {
        zeta(1.0) = INF; zeta(-2.0) = 0.0; zeta(-INF) = NAN; zeta(INF) = 1.0;
        zetac(1.0) = INF; zetac(INF) = 0.0;
        hurwitz_zeta(1.0, 2.0) = INF; hurwitz_zeta(0.5, 2.0) = NAN; hurwitz_zeta(2.0, 0.0) = INF;
        hurwitz_zeta(2.0, -1.0) = INF; hurwitz_zeta(2.5, -1.5) = NAN; hurwitz_zeta(INF, 1.0) = 1.0;
        hurwitz_zeta(INF, 0.5) = INF; hurwitz_zeta(2.0, INF) = 0.0;
        spence(1.0) = 0.0; spence(-1.0) = NAN;
        // The limit, where SciPy returns NaN.
        spence(INF) = -INF;
        exp1(0.0) = INF; exp1(-1.0) = NAN; exp1(INF) = 0.0; expi(0.0) = -INF; expi(INF) = INF;
        expi(-INF) = 0.0; expn(0, 0.0) = INF; expn(1, 0.0) = INF; expn(2, 0.0) = 1.0;
        expn(2, -1.0) = NAN; expn(2, INF) = 0.0; dawsn(INF) = 0.0; dawsn(-INF) = 0.0;
    }
    close(zeta(0.0), -0.5);
    close(hurwitz_zeta(2.0, -1.5), 9.379246644989124);
    // For large negative q another formula is used. Compare with direct terms.
    let direct: f64 = (0..30).map(|k| (-29.75 + f64::from(k)).powi(-3)).sum();
    close(hurwitz_zeta(3.0, -29.75), direct + hurwitz_zeta(3.0, 0.25));
    let half_pi = std::f64::consts::FRAC_PI_2;
    assert_eq!((sici(0.0), sici(INF)), ((0.0, -INF), (half_pi, 0.0)));
    assert!(sici(-INF).0 == -half_pi && sici(-INF).1.is_nan());
    assert_eq!((sici(-1.0).1, sici(-1.0).0), (sici(1.0).1, -sici(1.0).0));
    assert_eq!((shichi(0.0), shichi(-INF)), ((0.0, -INF), (-INF, INF)));
    assert_eq!((fresnel(INF), fresnel(-INF)), ((0.5, 0.5), (-0.5, -0.5)));
}

#[test]
fn elliptic_functions() {
    let half_pi = std::f64::consts::FRAC_PI_2;
    table! {
        // The first two are the limit, where SciPy returns NaN.
        elliprc(1.0, 0.0) = INF; elliprj(1.0, 1.0, 1.0, 0.0) = INF;
        elliprc(-1.0, 1.0) = NAN; elliprc(1.0, INF) = 0.0; elliprc(INF, 1.0) = 0.0;
        elliprc(0.0, -1.0) = 0.0; elliprf(0.0, 0.0, 1.0) = INF; elliprf(-1.0, 1.0, 1.0) = NAN;
        elliprf(1.0, 1.0, INF) = 0.0; elliprf(0.0, 0.0, 0.0) = INF; elliprd(0.0, 0.0, 1.0) = INF;
        elliprd(1.0, 1.0, 0.0) = INF; elliprd(1.0, 1.0, INF) = 0.0; elliprg(0.0, 0.0, 0.0) = 0.0;
        elliprg(0.0, 0.0, 1.0) = 0.5; elliprg(1.0, 1.0, INF) = INF; elliprg(-1.0, 1.0, 1.0) = NAN;
        elliprj(0.0, 0.0, 1.0, 1.0) = INF; elliprj(1.0, 1.0, 1.0, INF) = 0.0;
        // SciPy returns the principal value.
        elliprj(1.0, 2.0, 3.0, -1.0) = NAN;
        ellipk(1.0) = INF; ellipk(2.0) = NAN; ellipk(-INF) = 0.0; ellipk(0.0) = half_pi;
        ellipkm1(0.0) = INF; ellipkm1(-1.0) = NAN; ellipkm1(INF) = 0.0;
        ellipe(1.0) = 1.0; ellipe(2.0) = NAN; ellipe(-INF) = INF;
        ellipkinc(INF, 0.5) = INF; ellipkinc(-INF, 0.5) = -INF; ellipkinc(1.0, 2.0) = NAN;
        ellipkinc(1.0, -INF) = 0.0; ellipkinc(3.0, 1.0) = INF; ellipkinc(4.0, 2.0) = NAN;
        ellipkinc(0.0, 0.5) = 0.0; ellipeinc(INF, 0.5) = INF; ellipeinc(1.0, 2.0) = NAN;
        ellipeinc(1.0, -INF) = INF;
        agm(0.0, 1.0) = 0.0; agm(-1.0, 2.0) = NAN; agm(INF, 1.0) = INF; agm(INF, 0.0) = NAN;
        agm(-1.0, -2.0) = -agm(1.0, 2.0);
    }
    close(ellipe(0.0), half_pi);
    close(ellipeinc(3.0, 1.0), 2.0 - 3.0_f64.sin());
    let (sn, cn, dn, ph) = ellipj(1.0, 0.0);
    assert_eq!((sn, cn, dn, ph), (1.0_f64.sin(), 1.0_f64.cos(), 1.0, 1.0));
    let (sn, cn, dn, ph) = ellipj(1.0, 1.0);
    close(sn, 1.0_f64.tanh());
    close(cn, 0.6480542736638855);
    close(dn, 0.6480542736638855);
    close(ph, 0.8657694832396587);
    for (u, m) in [(1.0, -1.0), (1.0, 2.0), (INF, 0.5)] {
        assert!(ellipj(u, m).2.is_nan());
    }
    // F(phi | m) keeps going up across odd multiples of pi / 2.
    let values: Vec<f64> =
        (0..400).map(|i| ellipkinc(f64::from(i) * half_pi / 20.0, 0.7)).collect();
    assert!(values.windows(2).all(|w| w[0] < w[1]));
}

#[test]
fn bessel_functions() {
    table! {
        j0(0.0) = 1.0; j0(-2.0) = j0(2.0); j1(0.0) = 0.0; j1(-2.0) = -j1(2.0);
        y0(0.0) = -INF; y0(-1.0) = NAN; y1(0.0) = -INF; y1(-1.0) = NAN;
        i0e(INF) = 0.0; k0(0.0) = INF; k0(-1.0) = NAN; k0(INF) = 0.0; k1e(0.0) = INF; k1e(INF) = 0.0;
        // Limits at infinity, where SciPy returns NaN.
        j0(INF) = 0.0; j0(-INF) = 0.0; j1(INF) = 0.0; y0(INF) = 0.0; i0(INF) = INF; i0(-INF) = INF;
        i1(-INF) = -INF; jv(1.0, INF) = 0.0; yv(1.0, INF) = 0.0; iv(1.0, INF) = INF;
        ive(1.0, INF) = 0.0; ive(0.0, -INF) = 0.0; kv(INF, 1.0) = INF;
        jv(0.0, 0.0) = 1.0; jv(1.0, 0.0) = 0.0; jv(-1.0, 0.0) = 0.0; jv(-0.5, 0.0) = INF;
        jv(0.5, -1.0) = NAN; jv(2.0, -1.0) = jv(2.0, 1.0); jv(3.0, -1.0) = -jv(3.0, 1.0);
        jv(-1.0, 2.0) = -jv(1.0, 2.0); jv(INF, 1.0) = 0.0; jv(-1.5, 0.0) = -INF;
        yv(1.0, 0.0) = -INF; yv(1.0, -1.0) = NAN; yv(-1.0, 0.0) = INF;
        // Y of order -3/2 is a multiple of J of order 3/2. SciPy returns +inf.
        yv(-1.5, 0.0) = 0.0;
        iv(0.0, 0.0) = 1.0; iv(1.0, 0.0) = 0.0; iv(-1.0, 0.0) = 0.0; iv(-0.5, 0.0) = INF;
        // I of order -1.5 tends to -inf at 0, because gamma(-1/2) < 0. SciPy returns +inf.
        iv(-1.5, 0.0) = -INF;
        iv(0.5, -1.0) = NAN; iv(2.0, -1.0) = iv(2.0, 1.0); iv(3.0, -1.0) = -iv(3.0, 1.0);
        iv(INF, 1.0) = 0.0; ive(1.0, -1.0) = -ive(1.0, 1.0);
        kv(1.0, 0.0) = INF; kv(1.0, -1.0) = NAN; kv(1.0, INF) = 0.0; kv(-2.5, 1.0) = kv(2.5, 1.0);
        spherical_jn(0, 0.0) = 1.0; spherical_jn(1, 0.0) = 0.0; spherical_jn(1, INF) = 0.0;
        spherical_jn(1, -1.0) = -spherical_jn(1, 1.0); spherical_jn(2, -1.0) = spherical_jn(2, 1.0);
        spherical_yn(0, 0.0) = -INF; spherical_yn(0, -1.0) = -spherical_yn(0, 1.0);
        spherical_yn(1, -1.0) = spherical_yn(1, 1.0); spherical_yn(1, INF) = 0.0;
        spherical_in(0, 0.0) = 1.0; spherical_in(1, 0.0) = 0.0; spherical_in(1, INF) = INF;
        spherical_in(1, -INF) = -INF; spherical_kn(0, 0.0) = INF; spherical_kn(1, INF) = 0.0;
        spherical_kn(1, -1.0) = NAN;
    }
    // J of order -1/2 equals sqrt(2 / (pi x)) cos(x).
    close(jv(-0.5, 2.0), (1.0 / std::f64::consts::PI).sqrt() * 2.0_f64.cos());
    assert_eq!(airy(INF), (0.0, 0.0, INF, INF));
    let (ai, _, bi, bip) = airye(-1.0_f64);
    assert!(ai.is_nan());
    assert_eq!((bi, bip), (airy(-1.0).2, airy(-1.0).3));
}

#[test]
fn bessel_methods_agree_where_they_meet() {
    // J(v) Y(v + 1) - J(v + 1) Y(v) = -2 / (pi x) and
    // I(v) K(v + 1) + I(v + 1) K(v) = 1 / x join all regions. DLMF 10.5.2, 10.28.2.
    for i in 0..60 {
        let v = 0.45 * f64::from(i) + 0.013 * f64::from(i * i);
        for x in [0.3, 1.99, 2.0, 2.01, 7.0, 24.9, 25.1, 60.0, 199.0, 201.0, 450.0, 900.0] {
            let (j, y) = (jv(v, x) * yv(v + 1.0, x), jv(v + 1.0, x) * yv(v, x));
            if j.is_finite() && y.is_finite() {
                let error = ((j - y) * std::f64::consts::PI * x / 2.0 + 1.0).abs();
                assert!(error < 1e-11, "J, Y: v = {v}, x = {x}: {error:e}");
            }
            let products = ive(v, x) * kve(v + 1.0, x) + ive(v + 1.0, x) * kve(v, x);
            if products.is_finite() {
                let error = (products * x - 1.0).abs();
                assert!(error < 1e-11, "I, K: v = {v}, x = {x}: {error:e}");
            }
        }
    }
    for x in [0.5_f64, 1.0, 1.5, 3.9, 4.1, 7.9, 8.1, 30.0, 1e5] {
        let checks =
            [(j0(x), jv(0.0, x)), (y0(x), yv(0.0, x)), (j1(x), jv(1.0, x)), (y1(x), yv(1.0, x))];
        for (fast, general) in checks {
            assert!((fast - general).abs() < 1e-14, "x = {x}: {fast} and {general}");
        }
        close(i0e(x), ive(0.0, x));
        close(k1e(x), kve(1.0, x));
    }
}

#[test]
fn lambert_w() {
    let edge = -(-1.0_f64).exp();
    table! {
        lambertw(0.0, 0) = 0.0; lambertw(0.0, -1) = -INF; lambertw(INF, 0) = INF;
        lambertw(1.0, -1) = NAN; lambertw(-1.0, 0) = NAN; lambertw(1.0, 1) = NAN;
        lambertw(edge.next_down(), 0) = NAN;
    }
    // SciPy returns NaN at the rounded branch point.
    assert!((lambertw(edge, 0) + 1.0).abs() < 1e-7 && (lambertw(edge, -1) + 1.0).abs() < 1e-7);
}

#[test]
fn orthogonal_polynomials() {
    table! {
        eval_chebyt(3, 2.0) = 26.0; eval_chebyt(0, INF) = 1.0; eval_chebyt(3, -INF) = -INF;
        eval_legendre(4, -INF) = INF; eval_laguerre(3, INF) = -INF;
        eval_gegenbauer(2, 0.0, 0.5) = 0.0; eval_hermite(5000, 3000.0) = INF;
        eval_chebyt(4_000_000_000, 1.0) = 1.0; eval_chebyu(4_000_000_000, -1.0) = 4_000_000_001.0;
    }
    // Chebyshev polynomials are Jacobi polynomials with a = b = -1/2.
    close(eval_jacobi(2, -0.5, -0.5, 0.5), -0.1875);
    for n in 0..40 {
        let x = 0.37_f64;
        assert!((eval_chebyt(n, x) - (f64::from(n) * x.acos()).cos()).abs() < 1e-13);
    }
}

#[test]
fn quadrature_is_exact_for_polynomials() {
    // Symmetric rules, checked on the highest even power they integrate.
    for n in [1_usize, 2, 3, 10, 64, 150] {
        let (x, w) = roots_legendre(n).unwrap();
        let power = 2 * (n as i32 - 1);
        let got: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(power)).sum();
        assert!((got * f64::from(power + 1) / 2.0 - 1.0).abs() < 1e-12, "n = {n}: {got}");
        assert!(x.windows(2).into_iter().all(|p| p[0] < p[1]), "nodes are not sorted for n = {n}");
        assert!(w.iter().all(|&w| w > 0.0));
        // The closed forms agree with the general method.
        let (general, _) = roots_jacobi(n, 0.5, 0.5).unwrap();
        let (closed, weights) = roots_chebyu(n).unwrap();
        assert!(general.iter().zip(&closed).all(|(a, b)| (a - b).abs() < 1e-14));
        assert!((weights.sum() / std::f64::consts::FRAC_PI_2 - 1.0).abs() < 1e-13);
        let (general, _) = roots_gegenbauer(n, 0.0).unwrap();
        let (closed, _) = roots_chebyt(n).unwrap();
        assert!(general.iter().zip(&closed).all(|(a, b)| (a - b).abs() < 1e-14));
    }
    // The polynomials overflow f64 for these sizes, but the rules must not.
    let (x, w) = roots_hermite(800).unwrap();
    let second: f64 = x.iter().zip(&w).map(|(x, w)| w * x * x).sum();
    assert!((second / (std::f64::consts::PI.sqrt() / 2.0) - 1.0).abs() < 1e-11, "{second}");
    let (x, w) = roots_laguerre(400).unwrap();
    let fifth: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(5)).sum();
    assert!((fifth / 120.0 - 1.0).abs() < 1e-11, "{fifth}");
}

#[test]
fn invalid_quadrature_rules_are_an_error() {
    for result in [
        roots_legendre(0),
        roots_hermite(0),
        roots_chebyt(0),
        roots_chebyu(0),
        roots_laguerre(0),
        roots_legendre(usize::MAX),
        roots_chebyt(usize::MAX),
        roots_genlaguerre(3, -1.0),
        roots_gegenbauer(3, -0.5),
        roots_jacobi(3, 0.0, NAN),
    ] {
        assert!(matches!(result, Err(Error::InvalidArgument { .. })));
    }
    let message = roots_jacobi(3, -1.0, 0.0).unwrap_err().to_string();
    assert_eq!(message, "alpha must be greater than -1 and at most 500");
}

#[test]
fn array_versions() {
    let x = array![0.5, 1.0, 3.0];
    assert_eq!(arrays::j0(&x), x.mapv(j0));
    assert_eq!(arrays::expn(3, &x), x.mapv(|x| expn(3, x)));
    let (si, ci) = arrays::sici(&x);
    assert_eq!((si, ci), (x.mapv(|x| sici(x).0), x.mapv(|x| sici(x).1)));
    let (.., bip) = arrays::airy(&x);
    assert_eq!(bip, x.mapv(|x| airy(x).3));
    let (_, _, dn, _) = arrays::ellipj(&x, 0.4);
    assert_eq!(dn, x.mapv(|x| ellipj(x, 0.4).2));
    assert_eq!(arrays::lambertw(&x, 0), x.mapv(|x| lambertw(x, 0)));
    assert_eq!(arrays::eval_jacobi(4, 0.5, 1.5, &x), x.mapv(|x| eval_jacobi(4, 0.5, 1.5, x)));
    let table = arrays::jv(&array![[0.0], [2.5]], &x).unwrap();
    assert_eq!(table.shape(), [2, 3]);
    assert_eq!(table[[1, 2]], jv(2.5, 3.0));
    let y = arrays::elliprj(&x, &array![[2.0], [4.0]], &array![1.0], &array![0.7]).unwrap();
    assert_eq!(y.shape(), [2, 3]);
    assert_eq!(y[[1, 0]], elliprj(0.5, 4.0, 1.0, 0.7));
    assert!(arrays::elliprj(&x, &array![1.0, 2.0], &x, &x).is_err());
}

#[test]
fn log_sums() {
    same(arrays::logsumexp(&ndarray::Array1::<f64>::zeros(0)), -INF);
    same(arrays::logsumexp(&array![-INF, -INF]), -INF);
    same(arrays::logsumexp(&array![INF, -INF]), INF);
    same(arrays::logsumexp(&array![INF, NAN]), NAN);
    same(
        arrays::logsumexp(&array![[-1000.0, -1000.0], [-1000.0, -1000.0]]),
        -1000.0 + 4.0_f64.ln(),
    );
    // The small term is not lost next to the largest one.
    close(arrays::logsumexp(&array![0.0, -50.0]), (-50.0_f64).exp());
    let p = arrays::softmax(&array![1.0, 2.0, 3.0]);
    close(p.sum(), 1.0);
    close(p[2] / p[0], 2.0_f64.exp());
    assert!(arrays::softmax(&array![INF, 1.0]).iter().all(|p| p.is_nan()));
    assert_eq!(arrays::log_softmax(&array![1000.0, 1.0]), array![0.0, -999.0]);
}

#[test]
fn extreme_arguments_are_accurate() {
    // Found by random comparison: x^a underflows although the result does not.
    // The relative error of the result, from mpmath, is below 1e-12.
    let got: f64 = betaincc(24.0, 366.83260139960896, 0.8659206552642336);
    assert!((got / 2.2098890998691251e-285 - 1.0).abs() < 1e-12, "{got:e}");
    // An odd integer order beyond 2^52, where adding 1/2 would round.
    same(jv(-5118559784256909.0, 39.0), 0.0);
    // Student's t is normal here, and the mean of its beta distribution rounds to 1.
    close(stdtr(4.58e19, -0.001), ndtr(-0.001));
    close(stdtr(4.58e17, -0.0575), ndtr(-0.0575));
    // Leading asymptotic terms, exact to rounding here.
    close(ellipe(-1.6e308), 1.6e308_f64.sqrt());
    close(kve(14.0, 1.7e308), (std::f64::consts::FRAC_PI_2 / 1.7e308).sqrt());
    close(airye(1e240).0, 0.5 / (std::f64::consts::PI.sqrt() * 1e60));
    same(airy(1e240).3, INF);
}

#[test]
fn extreme_arguments_finish() {
    // Each of these once looped forever or could have.
    for (x, y, z) in [
        (5e-324, 5e-324, 1e308),
        (1e-320, 1e-300, f64::MAX),
        (1e308, 5e-324, 1.0),
        (5e-324, 5e-324, 0.0),
    ] {
        for value in
            [elliprf(x, y, z), elliprd(x, y, z), elliprg(x, y, z), elliprj(x, y, z, 1e-310)]
        {
            assert!(value >= 0.0, "{value} at {x:e}, {y:e}, {z:e}");
        }
    }
    same(hurwitz_zeta(1e300, 4e299), 0.0);
    assert!(agm(5e-324, 1.5e-323) >= 0.0);
}

#[test]
fn ndtri_exp_is_continuous_between_its_methods() {
    // The method changes at -1.4 and -780.
    for y in [-1.4_f64, -780.0] {
        let (above, below) = (ndtri_exp(y * (1.0 - 1e-15)), ndtri_exp(y * (1.0 + 1e-15)));
        assert!((above / below - 1.0).abs() < 1e-13, "{y}: {above:e} {below:e}");
    }
}

#[test]
fn stdtrit_round_trips_where_its_start_changes() {
    for df in [2.9_f64, 3.0, 5.0, 30.0, 1e4] {
        for p in [1e-200, 1e-12, 1e-3, 0.04, 0.3, 0.49, 0.499_999] {
            let back = stdtr(df, stdtrit(df, p));
            assert!((back / p - 1.0).abs() < 1e-11, "df {df}, p {p:e}: {back:e}");
        }
    }
}
