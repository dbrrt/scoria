//! The standard normal distribution.

use crate::erf::{erf_f64, erfcinv_exp, erfcx_f64};
use crate::util::{exp_square, ln_1p, normal_quantile, real_functions};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_2_PI, LN_2, PI, SQRT_2};

/// Up to this distance from 0, neither tail is small.
const CENTER: f64 = 0.75;

/// P(Z > x) for x >= CENTER.
fn upper_tail(x: f64) -> f64 {
    // Below the smallest subnormal number.
    if x > 39.0 { 0.0 } else { 0.5 * exp_square(x, -0.5) * erfcx_f64(x * FRAC_1_SQRT_2) }
}

pub(crate) fn ndtr_f64(x: f64) -> f64 {
    if x.abs() > CENTER {
        let tail = upper_tail(x.abs());
        if x < 0.0 { tail } else { 1.0 - tail }
    } else {
        0.5 + 0.5 * erf_f64(x * FRAC_1_SQRT_2)
    }
}

fn log_ndtr_f64(x: f64) -> f64 {
    if x == f64::NEG_INFINITY {
        x
    } else if x < -CENTER {
        (0.5 * erfcx_f64(-x * FRAC_1_SQRT_2)).ln() - 0.5 * x * x
    } else if x > CENTER {
        ln_1p(-upper_tail(x))
    } else {
        ndtr_f64(x).ln()
    }
}

pub(crate) fn ndtri_f64(p: f64) -> f64 {
    if (0.25..=0.75).contains(&p) {
        // The subtraction is exact.
        SQRT_2 * crate::erf::erfinv_f64(2.0 * (p - 0.5))
    } else {
        normal_quantile(p, 1.0 - p)
    }
}

fn ndtri_exp_f64(y: f64) -> f64 {
    if y == f64::NEG_INFINITY {
        return y;
    }
    if y.is_nan() || y > 0.0 {
        return f64::NAN;
    }
    if y > -0.5 {
        // Use the upper tail, which keeps the digits of a small y.
        return -ndtri_f64(-y.exp_m1());
    }
    if y > -1.4 {
        return ndtri_f64(y.exp());
    }
    if y > -780.0 {
        // ndtri(p) = -sqrt(2) erfcinv(2 p)
        return -SQRT_2 * erfcinv_exp(-y - LN_2);
    }
    // Beyond the fits. Newton on log_ndtr from its leading asymptotic term.
    let mut x = -(-2.0 * y - (-4.0 * PI * y).ln()).sqrt();
    for _ in 0..4 {
        let slope = FRAC_2_PI.sqrt() / erfcx_f64(-x * FRAC_1_SQRT_2);
        x -= (log_ndtr_f64(x) - y) / slope;
    }
    x
}

real_functions! {
    /// The cumulative probability P(Z ≤ x) of the standard normal distribution.
    ///
    /// - **Special values**: 0 at −∞ and 1 at ∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 8; 1e-12 for x ≥ −37.
    /// - **Method**: [`erfcx`](crate::erfcx()) times e^(−x²/2), without rounding
    ///   x² (DLMF 7.2.2).
    ///
    /// ```
    /// use scoria_special::ndtr;
    ///
    /// assert!((ndtr(1.959963984540054_f64) - 0.975).abs() < 1e-15);
    /// ```
    ndtr(x) = ndtr_f64;

    /// The logarithm of [`ndtr`], which stays finite where it underflows.
    ///
    /// - **Special values**: −∞ at −∞ and 0 at ∞.
    /// - **Tested accuracy**: 1e-14 for −30 ≤ x ≤ 8; 1e-12 for −1e100 ≤ x ≤ 37.
    /// - **Method**: as [`ndtr`].
    ///
    /// ```
    /// use scoria_special::{log_ndtr, ndtr};
    ///
    /// assert_eq!(ndtr(-40.0_f64), 0.0);
    /// assert!((log_ndtr(-40.0_f64) + 804.608442).abs() < 1e-5);
    /// ```
    log_ndtr(x) = log_ndtr_f64;

    /// The inverse of [`ndtr`]: the standard normal quantile.
    ///
    /// - **Special values**: −∞ at 0 and ∞ at 1; NaN outside \[0, 1\].
    /// - **Tested accuracy**: 1e-14 for 1e-10 ≤ p < 1; 1e-12 for p ≥ 1e-307 and
    ///   up to 1 − 1e-15.
    /// - **Method**: as [`erfcinv`](crate::erfcinv()).
    ///
    /// ```
    /// use scoria_special::ndtri;
    ///
    /// assert!((ndtri(0.975_f64) - 1.959963984540054).abs() < 1e-14);
    /// ```
    ndtri(p) = ndtri_f64;

    /// The inverse of [`log_ndtr`]: the quantile for a probability eʸ, which may
    /// be far too small for `f64`.
    ///
    /// - **Special values**: −∞ at −∞ and ∞ at 0; NaN for y > 0.
    /// - **Tested accuracy**: 1e-14 for −100 ≤ y ≤ −1e-3; 1e-12 for
    ///   −1e12 ≤ y ≤ −1e-20.
    /// - **Method**: [`ndtri`], and Newton iteration on [`log_ndtr`] below −700.
    ///
    /// ```
    /// use scoria_special::{log_ndtr, ndtri_exp};
    ///
    /// assert!((log_ndtr(ndtri_exp(-5000.0_f64)) + 5000.0).abs() < 1e-11);
    /// ```
    ndtri_exp(y) = ndtri_exp_f64;
}
