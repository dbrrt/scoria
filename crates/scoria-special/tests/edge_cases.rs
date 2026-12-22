//! Special values from the Edge Cases table and the scalar API contract.

use scoria_special::*;

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;

/// Equality that treats NaN as equal to NaN and tells the zeros apart.
#[track_caller]
fn same(got: f64, expected: f64) {
    let equal = (got.is_nan() && expected.is_nan())
        || (got == expected && got.is_sign_negative() == expected.is_sign_negative());
    assert!(equal, "got {got:?}, expected {expected:?}");
}

#[test]
fn nan_propagates() {
    for f in [gamma, gammaln, loggamma, gammasgn, digamma] {
        same(f(NAN), NAN);
    }
    for n in [0, 1, 2, 200] {
        same(polygamma(n, NAN), NAN);
    }
    for f in [beta, betaln, binom] {
        for x in [-1.0, 0.0, 1.0, 2.5, INF, NAN] {
            same(f(NAN, x), NAN);
            same(f(x, NAN), NAN);
        }
    }
    assert!(gamma(f32::NAN).is_nan());
}

#[test]
fn gamma_special_values() {
    same(gamma(0.0), INF);
    same(gamma(-0.0), -INF);
    same(gamma(INF), INF);
    for x in [-1.0, -2.0, -171.0, -1e300, -INF] {
        same(gamma(x), NAN);
    }
    same(gamma(172.0), INF);
    same(gamma(1e300), INF);
    same(gamma(-200.5), -0.0);
    same(gamma(-201.5), 0.0);
    same(gamma(5.0), 24.0);
    assert_eq!(gamma(36.0_f32), f32::INFINITY);
}

#[test]
fn log_gamma_special_values() {
    for x in [0.0, -0.0, -1.0, -50.0, -1e300, INF] {
        same(gammaln(x), INF);
    }
    same(gammaln(-INF), NAN);
    same(gammaln(1.0_f64).abs(), 0.0);
    same(gammaln(2.0_f64).abs(), 0.0);
    for x in [0.0, -0.0, INF] {
        same(loggamma(x), INF);
    }
    for x in [-0.5, -1.0, -1e-300, -INF] {
        same(loggamma(x), NAN);
    }
}

#[test]
fn gamma_sign_special_values() {
    same(gammasgn(0.0), 1.0);
    same(gammasgn(-0.0), -1.0);
    same(gammasgn(INF), 1.0);
    same(gammasgn(-0.5), -1.0);
    same(gammasgn(-1.5), 1.0);
    same(gammasgn(-1.0), NAN);
    same(gammasgn(-INF), NAN);
}

#[test]
fn digamma_special_values() {
    same(digamma(0.0), -INF);
    same(digamma(-0.0), INF);
    same(digamma(INF), INF);
    for x in [-1.0, -30.0, -1e300, -INF] {
        same(digamma(x), NAN);
    }
}

#[test]
fn polygamma_special_values() {
    for x in [0.0, -0.0, -1.0, -2.0, -25.0, -1e300] {
        same(polygamma(1, x), INF);
        same(polygamma(2, x), -INF);
        same(polygamma(3, x), INF);
    }
    same(polygamma(1, INF), 0.0);
    same(polygamma(2, INF), -0.0);
    same(polygamma(1, -INF), NAN);
    same(polygamma(1, 1e-200), INF);
    for x in [0.0, -0.0, -1.0, 0.3, 7.0, -2.5] {
        same(polygamma(0, x), digamma(x));
    }
    // Finite although 200! overflows.
    assert!(polygamma(200, 100.0_f64).is_finite());
    // Far left, trigamma at a half-integer tends to pi^2 (1/|x| short of it).
    let far = polygamma(1, -1e6_f64 - 0.5);
    assert!((far - 9.869_603_401_090_4).abs() < 1e-9, "{far}");
}

#[test]
fn beta_special_values() {
    for (a, b) in [(0.0, 1.0), (-0.0, 1.0), (0.0, 0.0), (-1.0, 2.0), (-3.0, 2.5), (0.0, INF)] {
        for f in [beta, betaln] {
            same(f(a, b), INF);
            same(f(b, a), INF);
        }
    }
    same(beta(-1.0, 1.0), -1.0);
    same(beta(-2.0, 2.0), 0.5);
    same(beta(-1.5_f64, -0.5).abs(), 0.0);
    same(betaln(-1.5, -0.5), -INF);
    same(beta(INF, 1.0), 0.0);
    same(betaln(INF, 1.0), -INF);
    same(beta(1000.0, 1000.0), 0.0);
}

#[test]
fn factorial_overflows_to_infinity() {
    assert_eq!(factorial::<f64>(0), 1.0);
    for n in [171, 172, 1000, u32::MAX] {
        same(factorial(n), INF);
    }
    assert!(factorial::<f32>(34).is_finite());
    assert_eq!(factorial::<f32>(35), f32::INFINITY);
}

#[test]
fn binom_special_values() {
    same(binom(0.0, 0.0), 1.0);
    same(binom(5.0, 2.0), 10.0);
    same(binom(52.0, 5.0), 2_598_960.0);
    for (n, k) in [(5.0, 7.0), (5.0, -1.0), (3.5, -2.0)] {
        same(binom(n, k), 0.0);
    }
    for (n, k) in [(-1.0, 0.0), (-3.0, 2.0), (-INF, 2.0), (5.0, INF), (INF, INF)] {
        same(binom(n, k), NAN);
    }
    same(binom(INF, 2.0), INF);
    same(binom(-2.5, 2.0), 4.375);
    same(binom(5.5, 7.0), -0.01611328125);
    same(binom(5.5_f64, 7.5).abs(), 0.0);
    same(binom(1e-20, 1.0), 1e-20);
    let negative_k = binom(5.0_f64, -1.5);
    assert!((negative_k + 0.018_090_205_541_802_733).abs() < 1e-15, "{negative_k}");
}
