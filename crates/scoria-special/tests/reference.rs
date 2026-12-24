//! Accuracy against mpmath reference data (FR-002, SC-002).
//!
//! Run with `--nocapture` to print the worst error of each function.

mod common;

use common::{Targets, check, check_f32, check_inverse};
use scoria_special::*;

const fn targets(core: f64, extended: f64, has_zeros: bool) -> Targets {
    Targets { core, extended, has_zeros }
}

macro_rules! unary {
    ($($name:ident: $targets:expr;)*) => {$(
        #[test]
        fn $name() {
            let t = $targets;
            check_f32(stringify!($name), t.has_zeros, |a| scoria_special::$name(a[0]), |a| scoria_special::$name(a[0]));
            check(stringify!($name), t, |a| scoria_special::$name(a[0]));
        }
    )*};
}

macro_rules! binary {
    ($($name:ident: $targets:expr;)*) => {$(
        #[test]
        fn $name() {
            let t = $targets;
            check_f32(stringify!($name), t.has_zeros, |a| scoria_special::$name(a[0], a[1]), |a| scoria_special::$name(a[0], a[1]));
            check(stringify!($name), t, |a| scoria_special::$name(a[0], a[1]));
        }
    )*};
}

mod against_mpmath {
    use super::{check, check_f32, targets};

    unary! {
        gamma: targets(1e-14, 1e-12, false);
        gammaln: targets(1e-14, 1e-12, true);
        loggamma: targets(1e-14, 1e-12, true);
        gammasgn: targets(0.0, 0.0, false);
        digamma: targets(1e-14, 1e-12, true);
        erf: targets(1e-14, 1e-13, false);
        erfc: targets(1e-14, 1e-13, false);
        erfcx: targets(1e-14, 1e-13, false);
        erfinv: targets(1e-14, 1e-13, false);
        erfcinv: targets(1e-14, 1e-13, false);
    }

    binary! {
        beta: targets(1e-14, 1e-12, false);
        betaln: targets(1e-14, 1e-12, true);
        binom: targets(1e-14, 1e-12, false);
        gammainc: targets(1e-12, 1e-10, false);
        gammaincc: targets(1e-12, 1e-10, false);
    }
}

#[test]
fn polygamma_reference() {
    check_f32(
        "polygamma",
        true,
        |a| polygamma(a[0] as u32, a[1]),
        |a| polygamma(a[0] as u32, a[1]),
    );
    check("polygamma", targets(1e-13, 1e-11, true), |a| polygamma(a[0] as u32, a[1]));
}

#[test]
fn factorial_reference() {
    check("factorial", targets(0.0, 0.0, false), |a| factorial(a[0] as u32));
}

#[test]
fn log_gamma_keeps_relative_accuracy_near_its_zeros() {
    // Stronger than the target: gammaln(1 + d) = -euler * d + (pi^2 / 12) d^2.
    let d = 2.0_f64.powi(-30);
    let expected = -std::f64::consts::EULER_GAMMA * d + 0.822_467_033_424_113_2 * d * d;
    let got = gammaln(1.0 + d);
    assert!(((got - expected) / expected).abs() < 1e-14, "{got:e} vs {expected:e}");
}

#[test]
fn betainc_reference() {
    check("betainc", targets(1e-12, 1e-10, false), |a| betainc(a[0], a[1], a[2]));
    check("betaincc", targets(1e-12, 1e-10, false), |a| betaincc(a[0], a[1], a[2]));
    check_f32("betainc", false, |a| betainc(a[0], a[1], a[2]), |a| betainc(a[0], a[1], a[2]));
    check_f32("betaincc", false, |a| betaincc(a[0], a[1], a[2]), |a| betaincc(a[0], a[1], a[2]));
}

#[test]
fn incomplete_inverses() {
    let t = || targets(1e-11, 1e-9, false);
    check_f32("gammaincinv", false, |a| gammaincinv(a[0], a[1]), |a| gammaincinv(a[0], a[1]));
    check_f32("gammainccinv", false, |a| gammainccinv(a[0], a[1]), |a| gammainccinv(a[0], a[1]));
    check_f32(
        "betaincinv",
        false,
        |a| betaincinv(a[0], a[1], a[2]),
        |a| betaincinv(a[0], a[1], a[2]),
    );
    check_f32(
        "betainccinv",
        false,
        |a| betainccinv(a[0], a[1], a[2]),
        |a| betainccinv(a[0], a[1], a[2]),
    );
    check_inverse("gammaincinv", t(), |a| gammaincinv(a[0], a[1]), |a, x| gammainc(a[0], x));
    check_inverse("gammainccinv", t(), |a| gammainccinv(a[0], a[1]), |a, x| gammaincc(a[0], x));
    check_inverse(
        "betaincinv",
        t(),
        |a| betaincinv(a[0], a[1], a[2]),
        |a, x| betainc(a[0], a[1], x),
    );
    check_inverse(
        "betainccinv",
        t(),
        |a| betainccinv(a[0], a[1], a[2]),
        |a, x| betaincc(a[0], a[1], x),
    );
}

#[test]
fn erfcinv_round_trip_in_the_far_tail() {
    let x: f64 = erfcinv(1e-300);
    assert!((erfc(x) / 1e-300 - 1.0).abs() < 1e-12, "{x}");
}

#[test]
fn integer_binomials_match_pascals_triangle() {
    let mut row = vec![1_u128];
    // Every coefficient up to n = 130 fits in u128.
    for n in 1..=130_u32 {
        let next: Vec<u128> = row.windows(2).map(|pair| pair[0] + pair[1]).collect();
        row = [vec![1], next, vec![1]].concat();
        for (k, &exact) in row.iter().enumerate() {
            let got: f64 = binom(f64::from(n), k as f64);
            // Small results must be exact, not just close.
            let tolerance = if exact < 100_000_000_000_000 { 0.0 } else { 1e-15 };
            let error = (got / exact as f64 - 1.0).abs();
            assert!(error <= tolerance, "binom({n}, {k}) = {got}, expected {exact}");
        }
    }
}

#[test]
fn large_incomplete_gamma_is_consistent() {
    // Shifting a by one crosses every method boundary for large a:
    // P(a, x) - P(a + 1, x) = x^a e^-x / gamma(a + 1). DLMF 8.8.5.
    for a in [100.0_f64, 101.5, 150.0, 400.0, 3e3, 1e5] {
        for i in -45..=60 {
            let x: f64 = a + f64::from(i) * 0.2 * a.sqrt();
            let density = (a * (x / a).ln() + (a - x) - (gammaln(a + 1.0) - a * a.ln() + a)).exp();
            let (lower, upper): (f64, f64) = (gammainc(a, x), gammaincc(a, x));
            assert!((lower + upper - 1.0).abs() < 1e-15, "a = {a}, x = {x}");
            let (small, next) =
                if x < a { (lower, gammainc(a + 1.0, x)) } else { (upper, gammaincc(a + 1.0, x)) };
            let error = ((small - next).abs() - density).abs() / small.max(next);
            assert!(error < 1e-10, "a = {a}, x = {x}: {error:e}");
        }
    }
}
