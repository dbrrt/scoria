//! Accuracy against mpmath reference data (FR-002, SC-002).
//!
//! Run with `--nocapture` to print the worst error of each function.

mod common;

use common::{Targets, check, check_f32};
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
    }

    binary! {
        beta: targets(1e-14, 1e-12, false);
        betaln: targets(1e-14, 1e-12, true);
        binom: targets(1e-14, 1e-12, false);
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
