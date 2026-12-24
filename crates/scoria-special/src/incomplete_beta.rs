//! Regularized incomplete beta functions and their inverses.

use crate::beta::{beta_f64, ln_a_beta};
use crate::util::{
    continued_fraction, halley, ln_1p_minus, ln_from_pair, normal_quantile, ratio_series,
    solve_log_newton, stirling_correction, tail_integral,
};
use scoria_core::Real;
use std::f64::consts::PI;

/// If both parameters are at least this large, the tails are integrated
/// numerically at a fixed cost.
const LARGE: f64 = 100.0;

/// Up to this x, the power series is faster than the continued fraction.
const SERIES_MAX_X: f64 = 0.7;
/// Up to this integer b, the finite sum is used.
const FINITE_MAX_B: f64 = 30.0;

/// I_x(a, b), its complement, and x^a y^b / B(a, b).
struct Tails {
    lower: f64,
    upper: f64,
    weight: f64,
}

/// Whether a and b are moderate, with a beta function between 1e-12 and 1e4.
fn is_moderate(a: f64, b: f64) -> bool {
    a.min(b) >= 1e-3 && a.max(b) < 20.0
}

/// x^a y^b / (a B(a, b)). Dividing by a here keeps this accurate for tiny a.
/// `beta` is B(a, b) if it is known.
fn weight_over_a(a: f64, b: f64, x: f64, y: f64, beta: Option<f64>) -> f64 {
    if is_moderate(a, b) {
        let exponent = a * ln_from_pair(x, y) + b * ln_from_pair(y, x);
        return exponent.exp() / (a * beta.unwrap_or_else(|| beta_f64(a, b)));
    }
    if a.min(b) < 10.0 {
        // Factor out the smaller parameter, which keeps tiny ones accurate.
        let (factor, ln_beta) =
            if a <= b { (1.0, ln_a_beta(a, b)) } else { (b / a, ln_a_beta(b, a)) };
        return factor * (a * ln_from_pair(x, y) + b * ln_from_pair(y, x) - ln_beta).exp();
    }
    // Stirling form around the mean, so that no large terms cancel.
    let sum = a + b;
    let offset = b * x - a * y;
    let ln_ratio_minus =
        |u: f64, ratio: f64| if u < -0.5 { ratio.ln() - u } else { ln_1p_minus(u) };
    let exponent = a * ln_ratio_minus(offset / a, x * (sum / a))
        + b * ln_ratio_minus(-offset / b, y * (sum / b));
    let correction = stirling_correction(sum) - stirling_correction(a) - stirling_correction(b);
    (b / sum / (2.0 * PI * a)).sqrt() * (exponent + correction).exp()
}

/// Both tails for finite a, b > 0 and x + y = 1 with x, y > 0, where the
/// smaller of x and y is exact. `beta` is B(a, b) if it is known.
fn tails(a: f64, b: f64, x: f64, y: f64, beta: Option<f64>) -> Tails {
    let sum = a + b;
    if sum == f64::INFINITY {
        // The distribution is far narrower than the spacing of f64.
        let lower = if x > (0.5 * a) / (0.5 * a + 0.5 * b) { 1.0 } else { 0.0 };
        return Tails { lower, upper: 1.0 - lower, weight: 0.0 };
    }
    // Work on the side of the mean where the methods converge.
    // Written with x and y, because the mean itself can round to 1.
    let swap = if a.min(b) >= LARGE {
        (a - 1.0) * y < (b - 1.0) * x
    } else {
        (a + 1.0) * y < (b + 1.0) * x
    };
    if swap {
        let (near, far, weight) = near_tail(b, a, y, x, beta);
        Tails { lower: far, upper: near, weight }
    } else {
        let (near, far, weight) = near_tail(a, b, x, y, beta);
        Tails { lower: near, upper: far, weight }
    }
}

/// I_x(a, b), its complement and the weight, for x below about the mean.
fn near_tail(a: f64, b: f64, x: f64, y: f64, beta: Option<f64>) -> (f64, f64, f64) {
    if b <= FINITE_MAX_B && a >= 1.0 && b == b.floor() {
        // x^a times the sum of (a)_j y^j / j! for j < b, from repeated use of
        // DLMF 8.17.21. The last term also gives the weight, so no beta function
        // is needed.
        let (mut term, mut sum) = (1.0, 1.0);
        for j in 1..b as u32 {
            let j = f64::from(j);
            term *= (a + (j - 1.0)) * y / j;
            sum += term;
        }
        // In two factors, since x^a can underflow where the result does not.
        let half = (0.5 * a * ln_from_pair(x, y)).exp();
        let near = (half * sum * half).min(1.0);
        return (near, 1.0 - near, half * (term * y * (a + (b - 1.0))) * half);
    }
    let weight_over_a = weight_over_a(a, b, x, y, beta);
    let weight = weight_over_a * a;
    if a.min(b) >= LARGE {
        // Integrate from x down to 0 with t = x (1 - v).
        let odds = x / y;
        let slope = ((a - 1.0) * y - (b - 1.0) * x) / y;
        let curvature = (a - 1.0) + (b - 1.0) * odds * odds;
        let h =
            |v: f64| slope * v - (a - 1.0) * ln_1p_minus(-v) - (b - 1.0) * ln_1p_minus(v * odds);
        let near = (weight / y * tail_integral(h, slope, curvature, 1.0)).min(1.0);
        return (near, 1.0 - near, weight);
    }
    if x <= SERIES_MAX_X {
        // DLMF 8.17.8. All terms are positive, and each is cheaper than a term
        // of the continued fraction.
        let (sum_ab, next) = (a + b - 1.0, a);
        let sum = ratio_series(|n| ((sum_ab + n) * x, next + n));
        let near = (weight_over_a * sum).min(1.0);
        let far = complement(near, a, b, x);
        return (near, far, weight);
    }
    // Continued fraction of Didonato and Morris, "Algorithm 708", ACM TOMS 18
    // (1992), eq. 9. It uses a - (a + b) x, which is formed without cancellation.
    let lambda = a * y - b * x;
    // 1 / (a + 2n - 1), from the previous term.
    let mut inverse_scale = 1.0 / (a + 1.0);
    let fraction = continued_fraction((lambda + 1.0) * inverse_scale, |n| {
        let per_scale = inverse_scale;
        inverse_scale = 1.0 / (a + 2.0 * n + 1.0);
        // The fraction is divided by a, which cancels a factor in the first
        // numerator. Adding n - 1 last keeps the digits of tiny parameters.
        let factor = if n == 1.0 { 1.0 } else { a + (n - 1.0) };
        let shared = (b - n) * x * n;
        let numerator = ((a + b + (n - 1.0)) * x * per_scale) * (factor * per_scale) * shared;
        let denominator =
            n + shared * per_scale + (a + n) * inverse_scale * (lambda + 1.0 + n * (1.0 + y));
        (numerator, denominator)
    });
    let near = (weight_over_a / fraction).clamp(0.0, 1.0);
    let far = complement(near, a, b, x);
    (near, far, weight)
}

/// 1 - near for near = I_x(a, b) and x below about the mean.
fn complement(near: f64, a: f64, b: f64, x: f64) -> f64 {
    // The subtraction only loses digits if the result is small.
    if a < 1.0 && near > 0.5 { complement_small_a(a, b, x).clamp(0.0, 1.0) } else { 1.0 - near }
}

/// 1 - I_x(a, b) for a < 1 and x below about the mean, from DLMF 8.17.7 with
/// the leading 1 removed. The result can be tiny.
fn complement_small_a(a: f64, b: f64, x: f64) -> f64 {
    let exponent = a * x.ln() - ln_a_beta(a, b);
    let (mut term, mut sum, mut n) = (1.0_f64, 0.0_f64, 0.0);
    while term.abs() > 1e-18 {
        n += 1.0;
        term *= (n - b) * x / n;
        sum += term / (a + n);
    }
    -exponent.exp_m1() - exponent.exp() * a * sum
}

/// (I, 1 - I) including the limits, or None outside the domain.
fn regularized(a: f64, b: f64, x: f64) -> Option<(f64, f64)> {
    if a.is_nan() || b.is_nan() || a < 0.0 || b < 0.0 || !(0.0..=1.0).contains(&x) {
        return None;
    }
    if (a == 0.0 && b == 0.0) || (a == f64::INFINITY && b == f64::INFINITY) {
        return None;
    }
    if x == 0.0 {
        return Some((0.0, 1.0));
    }
    if x == 1.0 || a == 0.0 || b == f64::INFINITY {
        return Some((1.0, 0.0));
    }
    if b == 0.0 || a == f64::INFINITY {
        return Some((0.0, 1.0));
    }
    let t = tails(a, b, x, 1.0 - x, None);
    Some((t.lower, t.upper))
}

/// Splits odds x / (1 - x) into (x, 1 - x) so that the pair sums to 1 and the
/// smaller one keeps its relative accuracy.
fn from_odds(odds: f64) -> (f64, f64) {
    if odds < 1.0 {
        let x = odds / (1.0 + odds);
        (x, 1.0 - x)
    } else {
        let y = 1.0 / (1.0 + odds);
        (1.0 - y, y)
    }
}

/// (I, 1 - I) at x = odds / (1 + odds), which keeps every digit of 1 - x.
pub(crate) fn at_odds(a: f64, b: f64, odds: f64) -> Option<(f64, f64)> {
    let (x, y) = if odds == f64::INFINITY { (1.0, 0.0) } else { from_odds(odds) };
    let interior = x > 0.0 && y > 0.0 && a > 0.0 && b > 0.0 && a.max(b) < f64::INFINITY;
    if interior {
        let t = tails(a, b, x, y, None);
        Some((t.lower, t.upper))
    } else {
        regularized(a, b, x)
    }
}

/// Solves I_x(a, b) = p for x, where q = 1 - p and the smaller of the two is
/// exact.
fn inverse(a: f64, b: f64, p: f64, q: f64) -> f64 {
    let odds = inverse_odds(a, b, p, q);
    if odds == f64::INFINITY { 1.0 } else { from_odds(odds).0 }
}

/// As [`inverse`], but returns the odds x / (1 - x).
pub(crate) fn inverse_odds(a: f64, b: f64, p: f64, q: f64) -> f64 {
    inverse_odds_from(a, b, p, q, None)
}

/// As [`inverse_odds`], starting from `guess` if there is one.
pub(crate) fn inverse_odds_from(a: f64, b: f64, p: f64, q: f64, guess: Option<f64>) -> f64 {
    let valid = |s: f64| s > 0.0 && s.is_finite();
    if !valid(a) || !valid(b) || !(0.0..=1.0).contains(&p) || !(0.0..=1.0).contains(&q) {
        return f64::NAN;
    }
    if p == 0.0 {
        return 0.0;
    }
    if q == 0.0 {
        return f64::INFINITY;
    }
    // Near the ends, I tends to x^a / (a B) and 1 - I to y^b / (b B).
    let beta = is_moderate(a, b).then(|| beta_f64(a, b));
    let ln_scaled_beta = |a: f64, b: f64| match beta {
        // The logarithm of a product near 1 would lose digits for small a.
        Some(beta) if a >= 0.1 => (a * beta).ln(),
        _ => ln_a_beta(a, b),
    };
    let x_small = ((ln_from_pair(p, q) + ln_scaled_beta(a, b)) / a).exp();
    if x_small * (1.0 + b) < 1e-17 {
        return x_small;
    }
    let y_small = ((ln_from_pair(q, p) + ln_scaled_beta(b, a)) / b).exp();
    if y_small * (1.0 + a) < 1e-17 {
        return 1.0 / y_small;
    }
    let normal = || {
        // The log-odds are close to normal.
        a / b * (normal_quantile(p, q) * (1.0 / a + 1.0 / b).sqrt()).exp()
    };
    // One more term of the expansions at the ends.
    let refined = |x: f64, a: f64, b: f64| x * (1.0 + (b - 1.0) * x / (a + 1.0));
    let start = if let Some(odds) = guess {
        odds
    } else if a.min(b) >= 10.0 {
        normal()
    } else if x_small * (1.0 + b) < 0.5 {
        let x = refined(x_small, a, b);
        x / (1.0 - x)
    } else if y_small * (1.0 + a) < 0.5 {
        let y = refined(y_small, b, a);
        (1.0 - y) / y
    } else if a.min(b) >= 0.4 {
        normal()
    } else if p <= q && x_small < 0.5 {
        x_small / (1.0 - x_small)
    } else if p > q && y_small < 0.5 {
        (1.0 - y_small) / y_small
    } else {
        a / b
    };
    let bend = (1.0 + a.min(b)).sqrt();
    solve_log_newton(start, |odds| {
        let (x, y) = from_odds(odds);
        if x == 0.0 {
            return (f64::INFINITY, 0.0);
        }
        if y == 0.0 {
            return (f64::NEG_INFINITY, 0.0);
        }
        let t = tails(a, b, x, y, beta);
        // Newton on the logarithm of the smaller tail, in the log-odds:
        // dI / d(ln odds) = weight.
        if p <= q {
            if t.lower == 0.0 {
                (f64::INFINITY, 0.0)
            } else {
                let slope = t.weight / t.lower;
                let step = ((p / t.lower).ln() / slope).max(-5.0);
                halley(step, slope, (a * y - b * x) - slope, bend)
            }
        } else if t.upper == 0.0 {
            (f64::NEG_INFINITY, 0.0)
        } else {
            let slope = t.weight / t.upper;
            let step = ((t.upper / q).ln() / slope).min(5.0);
            halley(step, slope, (a * y - b * x) + slope, bend)
        }
    })
}

/// The regularized incomplete beta function
/// Iₓ(a, b) = 1/B(a, b) ∫₀ˣ tᵃ⁻¹ (1 − t)ᵇ⁻¹ dt.
///
/// This is the cumulative probability of a beta distribution. Student's t, F
/// and binomial probabilities follow from it.
///
/// - **Special values**: 0 at x = 0 and 1 at x = 1. For 0 < x < 1, the result is
///   1 if a = 0 or b = ∞, and 0 if b = 0 or a = ∞. NaN for negative a or b,
///   x outside \[0, 1\], and where a and b are both 0 or both ∞.
/// - **Tested accuracy**: 1e-12 for 0.01 ≤ a, b ≤ 100; 1e-10 for
///   1e-10 ≤ a, b ≤ 1e5 within 20 standard deviations of the mean.
/// - **Method**: finite sum for small integer parameters, power series, continued
///   fraction and, for a, b ≥ 100, Gauss–Legendre integration of the tail
///   (DLMF 8.17.2, 8.17.4, 8.17.7, 8.17.8, 8.17.21).
///
/// ```
/// use scoria_special::betainc;
///
/// assert!((betainc(2.0_f64, 3.0, 0.5) - 0.6875).abs() < 1e-15);
/// ```
pub fn betainc<T: Real>(a: T, b: T, x: T) -> T {
    let tails = regularized(a.to_f64(), b.to_f64(), x.to_f64());
    T::from_f64(tails.map_or(f64::NAN, |t| t.0))
}

/// The complement 1 − Iₓ(a, b), accurate where it is small.
///
/// - **Special values**: one minus those of [`betainc`], with NaN at the same
///   points.
/// - **Tested accuracy**: as [`betainc`].
/// - **Method**: as [`betainc`].
///
/// ```
/// use scoria_special::betaincc;
///
/// // For a = 1 this is (1 - x)^b.
/// assert!((betaincc(1.0_f64, 40.0, 0.875) / 0.125_f64.powi(40) - 1.0).abs() < 1e-13);
/// ```
pub fn betaincc<T: Real>(a: T, b: T, x: T) -> T {
    let tails = regularized(a.to_f64(), b.to_f64(), x.to_f64());
    T::from_f64(tails.map_or(f64::NAN, |t| t.1))
}

/// The inverse of [`betainc`]: the x for which Iₓ(a, b) = p.
///
/// - **Special values**: 0 at p = 0 and 1 at p = 1. NaN for p outside \[0, 1\]
///   and unless a and b are positive and finite.
/// - **Tested accuracy**: 1e-11 for 0.5 ≤ a, b ≤ 100 and p ≥ 1e-10; 1e-9 for
///   0.3 ≤ a, b ≤ 1000 and p ≥ 1e-60. Where x is ill-conditioned, the accuracy
///   applies to Iₓ(a, b) instead.
/// - **Method**: bracketed Halley iteration on the logarithm of the smaller
///   tail.
///
/// ```
/// use scoria_special::betaincinv;
///
/// assert!((betaincinv(2.0_f64, 3.0, 0.6875) - 0.5).abs() < 1e-14);
/// ```
pub fn betaincinv<T: Real>(a: T, b: T, p: T) -> T {
    let p = p.to_f64();
    T::from_f64(inverse(a.to_f64(), b.to_f64(), p, 1.0 - p))
}

/// The inverse of [`betaincc`]: the x for which 1 − Iₓ(a, b) = q. It resolves
/// small upper-tail probabilities.
///
/// - **Special values**: 1 at q = 0 and 0 at q = 1; otherwise as
///   [`betaincinv`].
/// - **Tested accuracy**: as [`betaincinv`], in q.
/// - **Method**: as [`betaincinv`].
///
/// ```
/// use scoria_special::betainccinv;
///
/// assert!((betainccinv(2.0_f64, 3.0, 0.3125) - 0.5).abs() < 1e-14);
/// ```
pub fn betainccinv<T: Real>(a: T, b: T, q: T) -> T {
    let q = q.to_f64();
    T::from_f64(inverse(a.to_f64(), b.to_f64(), 1.0 - q, q))
}
