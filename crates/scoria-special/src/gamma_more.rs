//! Reciprocal gamma, Pochhammer symbol and multivariate gamma.

use crate::beta::ln_gamma_ratio;
use crate::digamma::digamma_f64;
use crate::gamma::{gamma_f64, gammaln_f64, gammasgn_f64, stirling_factors};
use crate::util::{is_gamma_pole, real_functions, sin_pi};
use scoria_core::Real;
use std::f64::consts::PI;

/// Below this magnitude gamma neither overflows nor underflows.
const GAMMA_SAFE: f64 = 170.0;

fn rgamma_f64(x: f64) -> f64 {
    if x == 0.0 {
        return x;
    }
    if x.is_nan() || x == f64::NEG_INFINITY {
        return f64::NAN;
    }
    if is_gamma_pole(x) || x > 200.0 {
        return 0.0;
    }
    if x.abs() < 20.0 {
        return 1.0 / gamma_f64(x);
    }
    let z = x.abs();
    let (p, q) = stirling_factors(z);
    if x > 0.0 {
        1.0 / p / q / p
    } else {
        // DLMF 5.5.3 with |x|, so that no argument is rounded.
        -(z * sin_pi(z) / PI) * p * q * p
    }
}

fn poch_f64(z: f64, m: f64) -> f64 {
    if z.is_nan() || m.is_nan() {
        return f64::NAN;
    }
    if m == 0.0 {
        return 1.0;
    }
    if z.is_infinite() || m.is_infinite() {
        let positive = z > 0.0 && m > f64::NEG_INFINITY;
        return match (positive, m > 0.0) {
            (true, true) => f64::INFINITY,
            (true, false) => 0.0,
            _ => f64::NAN,
        };
    }
    if m == m.floor() && m.abs() <= 30.0 {
        let steps = m.abs() as u32;
        return if m > 0.0 {
            (0..steps).map(|i| z + f64::from(i)).product()
        } else {
            1.0 / (1..=steps).map(|i| z - f64::from(i)).product::<f64>()
        };
    }
    let sum = z + m;
    if is_gamma_pole(z) {
        if !is_gamma_pole(sum) {
            return 0.0;
        }
        // Both poles cancel: (-1)^m gamma(1 - z) / gamma(1 - z - m).
        let sign = if m % 2.0 == 0.0 { 1.0 } else { -1.0 };
        return sign / poch_f64(1.0 - z, -m);
    }
    if is_gamma_pole(sum) {
        return f64::INFINITY;
    }
    // Rounding error of the sum (Knuth's two-sum), which gamma amplifies.
    let m_part = sum - z;
    let lost = (z - (sum - m_part)) + (m - m_part);
    if z.abs().max(sum.abs()) < GAMMA_SAFE {
        let correction = if lost == 0.0 { 1.0 } else { 1.0 + lost * digamma_f64(sum) };
        return gamma_f64(sum) / gamma_f64(z) * correction;
    }
    if z.min(sum) >= 10.0 {
        return if m > 0.0 {
            (-ln_gamma_ratio(m, z)).exp()
        } else {
            let correction = 1.0 + lost * (digamma_f64(sum) - digamma_f64(z));
            ln_gamma_ratio(-m, sum).exp() * correction
        };
    }
    let sign = gammasgn_f64(sum) * gammasgn_f64(z);
    sign * (gammaln_f64(sum) - gammaln_f64(z)).exp()
}

real_functions! {
    /// The reciprocal gamma function 1 / Γ(x), which has no poles.
    ///
    /// - **Special values**: 0 at zero and negative integers. `rgamma(-∞)` is
    ///   NaN; SciPy returns 0.
    /// - **Tested accuracy**: 1e-14 for −20 < x ≤ 100; 1e-12 for −169 < x < 170.
    /// - **Method**: as [`gamma`](crate::gamma()).
    ///
    /// ```
    /// use scoria_special::rgamma;
    ///
    /// assert_eq!(rgamma(5.0_f64), 1.0 / 24.0);
    /// assert_eq!(rgamma(-3.0_f64), 0.0);
    /// ```
    rgamma(x) = rgamma_f64;

    /// The Pochhammer symbol (z)ₘ = Γ(z + m) / Γ(z), for real m.
    ///
    /// - **Special values**: 1 at m = 0. Where only Γ(z) has a pole the result
    ///   is 0, and where only Γ(z + m) has one it is ∞.
    /// - **Tested accuracy**: 1e-14 for 0.01 ≤ z ≤ 20 and 0 ≤ m ≤ 20; 1e-12 for
    ///   z ≤ 1e4 and −29 ≤ m ≤ 60, and for −20 < z < 0 with integer m ≤ 15.
    /// - **Method**: a product for small integers m, otherwise a gamma quotient
    ///   or its Stirling form (DLMF 5.2.4, 5.2.5, 5.11.1).
    ///
    /// ```
    /// use scoria_special::poch;
    ///
    /// assert_eq!(poch(3.0_f64, 4.0), 3.0 * 4.0 * 5.0 * 6.0);
    /// ```
    poch(z, m) = poch_f64;
}

/// The logarithm of the multivariate gamma function of dimension d.
///
/// The cost is proportional to d.
///
/// - **Special values**: NaN unless a > (d − 1) / 2, where SciPy raises an
///   error. For d = 0 the result is 0.
/// - **Tested accuracy**: 1e-14 for d ≤ 10 and a − (d − 1) / 2 from 0.1 to 1e3.
/// - **Method**: sum of [`gammaln`](crate::gammaln()) (DLMF 35.3.4).
///
/// ```
/// use scoria_special::{gammaln, multigammaln};
///
/// assert_eq!(multigammaln(2.5_f64, 1), gammaln(2.5));
/// ```
pub fn multigammaln<T: Real>(a: T, d: u32) -> T {
    let (a, dimension) = (a.to_f64(), f64::from(d));
    let valid = a > 0.5 * (dimension - 1.0);
    T::from_f64(if d == 0 && !a.is_nan() {
        0.0
    } else if valid {
        let sum: f64 = (0..d).map(|j| gammaln_f64(a - 0.5 * f64::from(j))).sum();
        0.25 * dimension * (dimension - 1.0) * PI.ln() + sum
    } else {
        f64::NAN
    })
}
