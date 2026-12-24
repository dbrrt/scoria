//! Beta function, its logarithm, and binomial coefficients.

use crate::coefficients::FACTORIAL;
use crate::digamma::digamma_f64;
use crate::gamma::{LN_SQRT_2PI, gamma_f64, gammaln_1p, gammaln_f64, gammasgn_f64};
use crate::util::{is_gamma_pole, ln_1p, ln_1p_minus, stirling_correction, stirling_difference};
use scoria_core::Real;

/// Arguments from here on use the Stirling form.
const LARGE: f64 = 10.0;
/// Below this magnitude gamma neither overflows nor underflows.
const GAMMA_SAFE: f64 = 170.0;

/// gamma(a) gamma(b) / gamma(a + b), away from poles and overflow.
fn gamma_quotient(a: f64, b: f64) -> f64 {
    let sum = a + b;
    // Rounding error of the sum (Knuth's two-sum). gamma amplifies it, so
    // correct to first order: gamma(s + d) = gamma(s) (1 + d psi(s)).
    let b_part = sum - a;
    let lost = (a - (sum - b_part)) + (b - b_part);
    let correction = if lost == 0.0 {
        1.0
    } else if sum > 0.0 {
        // digamma within 0.12, which is plenty here.
        1.0 - lost * ((sum + 0.5).ln() - 1.0 / sum)
    } else {
        1.0 - lost * digamma_f64(sum)
    };
    gamma_f64(a) * (gamma_f64(b) / gamma_f64(sum)) * correction
}

/// ln(gamma(b) / gamma(a + b)) for 0 < a <= b and b >= 10, without cancelling
/// large logarithms.
pub(crate) fn ln_gamma_ratio(a: f64, b: f64) -> f64 {
    let ratio = a / b;
    let sum = a + b;
    // Written so that every term is proportional to a when a is small.
    0.5 * ln_1p(ratio) - b * ln_1p_minus(ratio) - a * sum.ln() + stirling_difference(a, b)
}

/// ln(a beta(a, b)) for a, b > 0. It keeps relative accuracy as a tends to 0,
/// where a beta(a, b) tends to 1.
pub(crate) fn ln_a_beta(a: f64, b: f64) -> f64 {
    if a >= 1.0 {
        return a.ln() + betaln_f64(a, b);
    }
    // gamma(b) / gamma(a + b) by recurrence up to b >= 10.
    // `grown` is the product of 1 + a / shifted, less 1.
    let (mut shifted, mut grown, mut ln_first) = (b, 0.0_f64, 0.0);
    if b < 1e-280 {
        // The first ratio could overflow.
        ln_first = if a / b < 1e100 { ln_1p(a / b) } else { a.ln() - b.ln() };
        shifted += 1.0;
    }
    while shifted < LARGE {
        let ratio = a / shifted;
        grown += ratio + grown * ratio;
        shifted += 1.0;
    }
    let ln_ratio = ln_first + ln_1p(grown);
    gammaln_1p(a) + ln_ratio + ln_gamma_ratio(a, shifted)
}

/// ln(beta(a, b)) for 10 <= a <= b.
fn betaln_large(a: f64, b: f64) -> f64 {
    let ratio = a / b;
    let correction = stirling_correction(a) + stirling_correction(b) - stirling_correction(a + b);
    LN_SQRT_2PI - 0.5 * b.ln() + (a - 0.5) * (ratio / (1.0 + ratio)).ln() - b * ratio.ln_1p()
        + correction
}

/// Results shared by beta and betaln: NaN, infinities, poles and zeros.
enum Case {
    Value(f64),
    /// Finite arguments a <= b that are not poles of gamma.
    Regular(f64, f64),
}

fn classify(a: f64, b: f64) -> Case {
    if a.is_nan() || b.is_nan() {
        return Case::Value(f64::NAN);
    }
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if a == f64::NEG_INFINITY {
        return Case::Value(f64::NAN);
    }
    if b == f64::INFINITY {
        return Case::Value(if a == 0.0 {
            f64::INFINITY
        } else if a > 0.0 && a.is_finite() {
            0.0
        } else {
            f64::NAN
        });
    }
    if is_gamma_pole(a) || is_gamma_pole(b) {
        // The poles of gamma(a) and gamma(a + b) cancel for an integer b with
        // 0 < b < 1 - a: beta(a, b) = (-1)^b beta(1 - a - b, b).
        let reflected = 1.0 - a - b;
        return if b > 0.0 && b == b.floor() && reflected > 0.0 {
            let sign = if b % 2.0 == 0.0 { 1.0 } else { -1.0 };
            Case::Value(sign * beta_f64(reflected, b))
        } else {
            Case::Value(f64::INFINITY)
        };
    }
    if is_gamma_pole(a + b) {
        return Case::Value(0.0);
    }
    Case::Regular(a, b)
}

pub(crate) fn beta_f64(a: f64, b: f64) -> f64 {
    match classify(a, b) {
        Case::Value(v) => v,
        Case::Regular(a, b) if a > 0.0 => {
            if b < LARGE {
                gamma_quotient(a, b)
            } else if a < LARGE {
                gamma_f64(a) * ln_gamma_ratio(a, b).exp()
            } else {
                betaln_large(a, b).exp()
            }
        }
        Case::Regular(a, b) => {
            if a.abs().max(b.abs()).max((a + b).abs()) < GAMMA_SAFE {
                gamma_quotient(a, b)
            } else {
                let sign = gammasgn_f64(a) * gammasgn_f64(b) * gammasgn_f64(a + b);
                sign * (gammaln_f64(a) + gammaln_f64(b) - gammaln_f64(a + b)).exp()
            }
        }
    }
}

pub(crate) fn betaln_f64(a: f64, b: f64) -> f64 {
    match classify(a, b) {
        // Where the poles cancel, the logarithm must not go through an
        // underflowing beta.
        Case::Value(v) if v.is_finite() && a.is_finite() && b.is_finite() => {
            let (a, b) = if a <= b { (a, b) } else { (b, a) };
            if is_gamma_pole(a) { betaln_f64(1.0 - a - b, b) } else { v.abs().ln() }
        }
        Case::Value(v) => v.abs().ln(),
        Case::Regular(a, b) => {
            if a > 0.0 && b >= LARGE {
                if a < LARGE { gammaln_f64(a) + ln_gamma_ratio(a, b) } else { betaln_large(a, b) }
            } else {
                let direct = if a > 0.0 { gamma_quotient(a, b).ln() } else { f64::NAN };
                if direct.is_finite() {
                    direct
                } else {
                    gammaln_f64(a) + gammaln_f64(b) - gammaln_f64(a + b)
                }
            }
        }
    }
}

pub(crate) fn binom_f64(n: f64, k: f64) -> f64 {
    let n_is_integer = n == n.floor();
    if n.is_nan() || !k.is_finite() || (n_is_integer && n < 0.0) {
        return f64::NAN;
    }
    if k == k.floor() {
        if k < 0.0 || (n_is_integer && k > n) {
            return 0.0;
        }
        if n == f64::INFINITY {
            return if k == 0.0 { 1.0 } else { f64::INFINITY };
        }
        if n_is_integer {
            return binom_integer(n, k.min(n - k));
        }
        if k <= 100.0 {
            return (1..=k as u32).map(f64::from).fold(1.0, |c, i| c * ((n - (i - 1.0)) / i));
        }
    }
    if n == f64::INFINITY {
        return f64::NAN;
    }
    let rest = n - k + 1.0;
    if is_gamma_pole(rest) {
        return 0.0;
    }
    if n > -1.0 && k > -1.0 && rest > 0.0 {
        return 1.0 / ((n + 1.0) * beta_f64(rest, k + 1.0));
    }
    let (top, bottom) = (n + 1.0, k + 1.0);
    if top.abs().max(bottom.abs()).max(rest.abs()) < GAMMA_SAFE {
        return gamma_f64(top) / gamma_f64(bottom) / gamma_f64(rest);
    }
    let sign = gammasgn_f64(top) * gammasgn_f64(bottom) * gammasgn_f64(rest);
    sign * (gammaln_f64(top) - gammaln_f64(bottom) - gammaln_f64(rest)).exp()
}

/// Integers 0 <= k <= n / 2.
fn binom_integer(n: f64, k: f64) -> f64 {
    if let Some(top) = FACTORIAL.get(n as usize) {
        // Five roundings, so a result below 1e14 is off by less than 0.1 and
        // rounds to the exact integer.
        let quotient = top / FACTORIAL[k as usize] / FACTORIAL[(n - k) as usize];
        return if quotient < 1e14 { quotient.round() } else { quotient };
    }
    // Every partial product is itself a binomial coefficient, so the
    // arithmetic is exact until it outgrows u128.
    const EXACT_F64: f64 = 9_007_199_254_740_992.0; // 2^53
    let mut i = 1.0;
    let mut result = 1.0;
    if n < EXACT_F64 {
        let n = n as u128;
        let mut exact = 1_u128;
        while i <= k {
            let step = i as u128;
            let Some(product) = exact.checked_mul(n - step + 1) else { break };
            exact = product / step;
            i += 1.0;
        }
        result = exact as f64;
    }
    // Each step at least doubles the result for small i, so this overflows
    // after about a thousand steps at most.
    while i <= k && result.is_finite() {
        result *= (n - (i - 1.0)) / i;
        i += 1.0;
    }
    result
}

/// The beta function B(a, b) = Γ(a) Γ(b) / Γ(a + b).
///
/// - **Special values**: ∞ at poles. If a is a non-positive integer and b an
///   integer with 0 < b < 1 − a, the limit is finite: B(−1, 1) = −1.
/// - **Tested accuracy**: 1e-14 for 0.01 ≤ a, b ≤ 20; 1e-12 for
///   1e-10 ≤ a, b ≤ 500 and for non-integers in (−20, 20).
/// - **Method**: gamma quotient corrected for the rounding of a + b, and the
///   Stirling series for large arguments (DLMF 5.12.1, 5.11.1).
/// - **Difference from SciPy**: every pole gives +∞; SciPy 1.18.1 returns −∞
///   for some, such as B(−1, −1).
///
/// ```
/// use scoria_special::beta;
///
/// assert!((beta(0.5_f64, 0.5) - std::f64::consts::PI).abs() < 1e-14);
/// ```
pub fn beta<T: Real>(a: T, b: T) -> T {
    T::from_f64(beta_f64(a.to_f64(), b.to_f64()))
}

/// The natural logarithm of |B(a, b)|. It stays finite where [`beta`]
/// underflows.
///
/// - **Special values**: ∞ at the poles of beta and −∞ at its zeros.
/// - **Tested accuracy**: 1e-14 for 0.01 ≤ a, b ≤ 1e3; 1e-12 for
///   1e-10 ≤ a, b ≤ 1e10. Negative arguments are not covered by reference data.
/// - **Method**: as [`beta`], with the logarithm taken analytically.
///
/// ```
/// use scoria_special::betaln;
///
/// assert!((betaln(1000.0_f64, 1000.0) + 1388.482601635902).abs() < 1e-11);
/// ```
pub fn betaln<T: Real>(a: T, b: T) -> T {
    T::from_f64(betaln_f64(a.to_f64(), b.to_f64()))
}

/// The binomial coefficient Γ(n + 1) / (Γ(k + 1) Γ(n − k + 1)) for real n and k.
///
/// - **Special values**: 0 for integer k < 0, and for integers k > n ≥ 0. NaN
///   for negative integer n and for infinite k.
/// - **Tested accuracy**: 1e-14 for integers up to n = 100, and for real n in
///   (0, 20) with integer k ≤ 20; 1e-12 for integers up to n = 1000 and real
///   0 < k < n ≤ 500. Real arguments far outside this range lose accuracy.
/// - **Method**: factorials up to n = 170, then exact integer arithmetic while it
///   fits, then products; for real k, the relation to beta (DLMF 1.2.6, 5.12.1).
/// - **Difference from SciPy**: k = −∞ gives NaN, not 0.
///
/// ```
/// use scoria_special::binom;
///
/// assert_eq!(binom(5.0, 2.0), 10.0);
/// assert_eq!(binom(-2.5, 2.0), 4.375);
/// ```
pub fn binom<T: Real>(n: T, k: T) -> T {
    T::from_f64(binom_f64(n.to_f64(), k.to_f64()))
}
