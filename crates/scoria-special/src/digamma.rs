//! Digamma and its derivatives.

use crate::coefficients::{DIGAMMA_1_2, DIGAMMA_ROOT_HI, DIGAMMA_ROOT_LO, FACTORIAL};
use crate::gamma::gammaln_f64;
use crate::util::{chebyshev, cot_pi, is_gamma_pole};
use scoria_core::Real;
use std::f64::consts::PI;

/// Bernoulli numbers B(2), B(4), ..., B(24).
const BERNOULLI: [f64; 12] = [
    1.0 / 6.0,
    -1.0 / 30.0,
    1.0 / 42.0,
    -1.0 / 30.0,
    5.0 / 66.0,
    -691.0 / 2730.0,
    7.0 / 6.0,
    -3617.0 / 510.0,
    43_867.0 / 798.0,
    -174_611.0 / 330.0,
    854_513.0 / 138.0,
    -236_364_091.0 / 2730.0,
];

pub(crate) fn digamma_f64(x: f64) -> f64 {
    if x == 0.0 {
        return f64::NEG_INFINITY.copysign(-x);
    }
    if x.is_nan() || x == f64::NEG_INFINITY || is_gamma_pole(x) {
        return f64::NAN;
    }
    if x < 0.0 {
        // Reflection written with |x|, which is exact. DLMF 5.5.2, 5.5.4.
        let z = -x;
        return digamma_f64(z) + 1.0 / z + PI * cot_pi(z);
    }
    if x < 1.0 {
        return digamma_f64(x + 1.0) - 1.0 / x;
    }
    if x < 10.0 {
        let shift = x.floor() - 1.0;
        let y = x - shift;
        let root_distance = (y - DIGAMMA_ROOT_HI) - DIGAMMA_ROOT_LO;
        let base = root_distance * chebyshev(&DIGAMMA_1_2, 1.0, 2.0, y);
        return (1..=shift as u32).fold(base, |sum, i| sum + 1.0 / (x - f64::from(i)));
    }
    // DLMF 5.11.2. Eight terms leave an error below 1e-16 at x = 10.
    let z2 = 1.0 / (x * x);
    let series = (0..8).rev().fold(0.0, |sum, i| (sum + BERNOULLI[i] / (2 * i + 2) as f64) * z2);
    x.ln() - 0.5 / x - series
}

/// n! / y^(n+1) for y > 0 without intermediate overflow.
fn pole_term(n: u32, y: f64) -> f64 {
    lead(n, y) / y
}

/// n! / y^n for y > 0 without intermediate overflow.
fn lead(n: u32, y: f64) -> f64 {
    let n_f64 = f64::from(n);
    let power = y.powf(n_f64);
    match FACTORIAL.get(n as usize) {
        Some(factorial) if power.is_normal() => factorial / power,
        _ => (gammaln_f64(n_f64 + 1.0) - n_f64 * y.ln()).exp(),
    }
}

/// n! zeta(n + 1, x) for x > 0 and n >= 1, by Euler-Maclaurin summation
/// (DLMF 25.11.5). The sum is scaled by x^(n+1), so only the result can overflow.
fn scaled_zeta(n: u32, x: f64) -> f64 {
    let s = f64::from(n) + 1.0;
    // From here on, the correction terms shrink by at least a factor of 5.
    let start = s + 15.0;
    let (mut sum, mut w, mut k) = (0.0, x, 0.0);
    while w < start {
        let term = (x / w).powf(s);
        sum += term;
        if term < 1e-18 * sum {
            return lead(n, x) * (sum / x);
        }
        k += 1.0;
        w = x + k;
    }
    // Term j is B(2j) / (2j)! * s (s+1) ... (s+2j-2) / w^(2j-1).
    let mut tail = w / (s - 1.0) + 0.5;
    let mut factor = s / (2.0 * w);
    for (i, b) in BERNOULLI.iter().enumerate() {
        tail += b * factor;
        let j = 2.0 * i as f64;
        factor *= ((s + j + 1.0) / w) * ((s + j + 2.0) / w) / ((j + 3.0) * (j + 4.0));
    }
    lead(n, x) * ((sum + (x / w).powf(s) * tail) / x)
}

pub(crate) fn polygamma_f64(n: u32, x: f64) -> f64 {
    if n == 0 {
        return digamma_f64(x);
    }
    if x.is_nan() || x == f64::NEG_INFINITY {
        return f64::NAN;
    }
    // psi_n(x) = (-1)^(n+1) n! zeta(n+1, x). DLMF 5.15.1.
    let sign = if n % 2 == 1 { 1.0 } else { -1.0 };
    if x == f64::INFINITY {
        return sign * 0.0;
    }
    if is_gamma_pole(x) {
        return sign * f64::INFINITY;
    }
    if x > 0.0 {
        return sign * scaled_zeta(n, x);
    }
    // For y < 0, y^-(n+1) has the sign (-1)^(n+1), which is `sign` too.
    let floor = x.floor();
    let sum = if x > -20.0 {
        // Add the terms with negative base one by one.
        let steps = (-floor) as u32;
        let negative: f64 = (0..steps).map(|k| pole_term(n, -(x + f64::from(k)))).sum();
        scaled_zeta(n, x - floor) + sign * negative
    } else {
        // Terms with negative base are zeta(s, 1 - f) without its far tail,
        // where f is the fractional part. Both f and 1 - f are exact here.
        let f = x - floor;
        scaled_zeta(n, f) + sign * (scaled_zeta(n, 1.0 - f) - scaled_zeta(n, 1.0 - x))
    };
    sign * sum
}

/// The digamma function ψ(x) = Γ′(x) / Γ(x).
///
/// - **Special values**: ψ(+0) = −∞ and ψ(−0) = ∞; NaN at negative integers and
///   −∞.
/// - **Tested accuracy**: 1e-14 for 0.01 ≤ x ≤ 1e6; 1e-12 for
///   1e-300 ≤ x ≤ 1e15 and −100 < x < 0.
/// - **Method**: Chebyshev fit that factors out the positive root, recurrence,
///   asymptotic series and reflection (DLMF 5.5.2, 5.5.4, 5.11.2).
///
/// ```
/// use scoria_special::digamma;
///
/// let euler = 0.5772156649015329_f64;
/// assert!((digamma(1.0) + euler).abs() < 1e-15);
/// ```
pub fn digamma<T: Real>(x: T) -> T {
    T::from_f64(digamma_f64(x.to_f64()))
}

/// The polygamma function ψ⁽ⁿ⁾(x), the n-th derivative of [`digamma`].
///
/// - **Special values**: order 0 is [`digamma`]. For n ≥ 1, zero and negative
///   integers give ∞ for odd n and −∞ for even n.
/// - **Tested accuracy**: 1e-13 for n ≤ 10 and 0.01 ≤ x ≤ 1e3; 1e-11 for
///   n ≤ 100 and 0.01 ≤ x ≤ 1e6, and for n ≤ 5 and −30 < x < 0.
/// - **Method**: Hurwitz zeta by Euler–Maclaurin summation (DLMF 5.15.1,
///   25.11.5).
/// - **Differences from SciPy**: x = −∞ gives NaN, not ∞. Large orders stay
///   finite where the result fits; SciPy 1.18.1 returns NaN for order 200 at
///   x = 100. The order is one integer per call.
///
/// ```
/// use scoria_special::polygamma;
///
/// let trigamma = std::f64::consts::PI.powi(2) / 6.0;
/// assert!((polygamma(1, 1.0_f64) - trigamma).abs() < 1e-14);
/// ```
pub fn polygamma<T: Real>(n: u32, x: T) -> T {
    T::from_f64(polygamma_f64(n, x.to_f64()))
}
