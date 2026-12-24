//! Regularized incomplete gamma functions and their inverses.

use crate::coefficients::{TEMME_0, TEMME_1, TEMME_2, TEMME_3, TEMME_4, TEMME_5, TEMME_6, TEMME_7};
use crate::erf::erfcx_f64;
use crate::gamma::{gamma_f64, gammaln_1p, gammaln_f64};
use crate::util::{
    continued_fraction, halley, ln_1p_minus, ln_from_pair, normal_quantile, polynomial,
    ratio_series, solve_log_newton, stirling_correction, tail_integral,
};
use scoria_core::Real;
use std::f64::consts::PI;

/// From this a on, the tails come from an asymptotic expansion around the mean
/// and from numerical integration elsewhere, both at a fixed cost. The series and the continued fraction need about sqrt(a) terms near the mean.
const LARGE: f64 = 100.0;

/// Both regularized functions and x^a e^-x / gamma(a), which is x times the
/// density at x.
struct Tails {
    lower: f64,
    upper: f64,
    weight: f64,
}

impl Tails {
    fn from_lower(lower: f64, weight: f64) -> Self {
        let lower = lower.min(1.0);
        Tails { lower, upper: 1.0 - lower, weight }
    }

    fn from_upper(upper: f64, weight: f64) -> Self {
        let upper = upper.min(1.0);
        Tails { lower: 1.0 - upper, upper, weight }
    }
}

/// x^a e^-x / gamma(a + 1). Dividing by a here, not later, keeps this accurate
/// when a is subnormal.
fn weight_over_a(a: f64, x: f64) -> f64 {
    if a < 10.0 {
        // Halving the exponent avoids underflow while x^a is still large.
        let half = (-0.5 * x).exp();
        return half * x.powf(a) * half / gamma_f64(1.0 + a);
    }
    // Stirling form around x = a, so that no large terms cancel.
    let u = (x - a) / a;
    let exponent = if u < -0.5 { (x / a).ln() - u } else { ln_1p_minus(u) };
    (a * exponent - stirling_correction(a)).exp() / (2.0 * PI * a).sqrt()
}

/// The tail on the side of x away from a, and whether it is the lower one, from
/// Temme's uniform expansion (DLMF 8.12) for a >= 100. None where x / a is
/// outside about [0.3, 2.36], the range of the coefficients.
fn temme(a: f64, x: f64) -> Option<(f64, bool)> {
    let u = (x - a) / a;
    let half_eta2 = -ln_1p_minus(u);
    if half_eta2.is_nan() || half_eta2 > 0.5 {
        return None;
    }
    let below = u < 0.0;
    let size = (2.0 * half_eta2).sqrt();
    let eta = if below { -size } else { size };
    let z = 1.0 / a;
    let c = [
        polynomial(&TEMME_0, eta),
        polynomial(&TEMME_1, eta),
        polynomial(&TEMME_2, eta),
        polynomial(&TEMME_3, eta),
        polynomial(&TEMME_4, eta),
        polynomial(&TEMME_5, eta),
        polynomial(&TEMME_6, eta),
        polynomial(&TEMME_7, eta),
    ];
    let series = polynomial(&c, z) / (2.0 * PI * a).sqrt();
    // erfc(r) = exp(-r^2) erfcx(r), which shares the exponential with the series.
    let half_erfcx = 0.5 * erfcx_f64(size * (0.5 * a).sqrt());
    let scaled = if below { half_erfcx - series } else { half_erfcx + series };
    Some(((-a * half_eta2).exp() * scaled, below))
}

/// P and Q for finite a > 0 and finite x > 0.
fn tails(a: f64, x: f64) -> Tails {
    let weight_over_a = weight_over_a(a, x);
    let weight = weight_over_a * a;
    if a >= LARGE {
        if let Some((near, below)) = temme(a, x) {
            return if below {
                Tails::from_lower(near, weight)
            } else {
                Tails::from_upper(near, weight)
            };
        }
        // Integrate outwards from x, on the side away from the mode a - 1.
        let slope = (x - a) + 1.0;
        return if slope < 0.0 {
            let h = |v: f64| -slope * v - (a - 1.0) * ln_1p_minus(-v);
            Tails::from_lower(weight * tail_integral(h, -slope, a - 1.0, 1.0), weight)
        } else {
            let h = |v: f64| slope * v - (a - 1.0) * ln_1p_minus(v);
            Tails::from_upper(weight * tail_integral(h, slope, a - 1.0, f64::INFINITY), weight)
        };
    }
    if x >= 1.5 && x >= a + 1.0 {
        if weight == 0.0 {
            return Tails::from_upper(0.0, 0.0);
        }
        // DLMF 8.9.2, in the contracted form.
        let fraction = continued_fraction(x + 1.0 - a, |n| (n * (a - n), x + 2.0 * n + 1.0 - a));
        return Tails::from_upper(weight / fraction, weight);
    }
    // DLMF 8.11.4: all terms are positive.
    let lower = weight_over_a * ratio_series(|k| (x, a + k));
    if a < 1.0 && x < 1.5 {
        // Q can be tiny here, so 1 - P would lose it.
        let upper = upper_small_a(a, x).clamp(0.0, 1.0);
        return Tails { lower: lower.min(1.0), upper, weight };
    }
    Tails::from_lower(lower, weight)
}

/// Q(a, x) for a < 1 and small x, from DLMF 8.7.1 with the leading 1 removed.
fn upper_small_a(a: f64, x: f64) -> f64 {
    let exponent = a * x.ln() - gammaln_1p(a);
    let (mut term, mut sum, mut n) = (1.0_f64, 0.0_f64, 0.0);
    while term.abs() > 1e-18 {
        n += 1.0;
        term *= -x / n;
        sum += term / (a + n);
    }
    -exponent.exp_m1() - exponent.exp() * a * sum
}

/// (P, Q) including the limits, or None outside the domain.
fn regularized(a: f64, x: f64) -> Option<(f64, f64)> {
    if a.is_nan() || x.is_nan() || a < 0.0 || x < 0.0 {
        return None;
    }
    if (a == 0.0 && x == 0.0) || (a == f64::INFINITY && x == f64::INFINITY) {
        return None;
    }
    if x == 0.0 || a == f64::INFINITY {
        return Some((0.0, 1.0));
    }
    if a == 0.0 || x == f64::INFINITY {
        return Some((1.0, 0.0));
    }
    let t = tails(a, x);
    Some((t.lower, t.upper))
}

/// Solves P(a, x) = p, where q = 1 - p and the smaller of the two is exact.
fn inverse(a: f64, p: f64, q: f64) -> f64 {
    if a.is_nan() || a < 0.0 || !(0.0..=1.0).contains(&p) || !(0.0..=1.0).contains(&q) {
        return f64::NAN;
    }
    if p == 0.0 {
        return 0.0;
    }
    if q == 0.0 {
        return f64::INFINITY;
    }
    if a == 0.0 || a == f64::INFINITY {
        return f64::NAN;
    }
    // P(a, x) tends to x^a / gamma(a + 1) for small x.
    let ln_gamma = if a <= 1.0 { gammaln_1p(a) } else { gammaln_f64(a + 1.0) };
    let small = ((ln_from_pair(p, q) + ln_gamma) / a).exp();
    if small < 1e-17 {
        return small;
    }
    // Wilson-Hilferty approximation (DLMF 8.12 discusses the normal limit).
    let c = 1.0 / (9.0 * a);
    let cube_root = 1.0 - c + normal_quantile(p, q) * c.sqrt();
    let start = if a >= 1.0 && cube_root > 0.1 { a * cube_root.powi(3) } else { small };
    let bend = (1.0 + a).sqrt();
    solve_log_newton(start, |x| {
        let t = tails(a, x);
        // Newton on the logarithm of the smaller tail, which is concave in
        // ln x. d(ln P) / d(ln x) = weight / P.
        if p <= q {
            if t.lower == 0.0 {
                (f64::INFINITY, 0.0)
            } else {
                let slope = t.weight / t.lower;
                let step = (p / t.lower).ln() / slope;
                halley(step, slope, (a - x) - slope, bend)
            }
        } else if t.upper == 0.0 {
            (f64::NEG_INFINITY, 0.0)
        } else {
            let slope = t.weight / t.upper;
            // Where Q is flat, the step can be far too long.
            let step = ((t.upper / q).ln() / slope).min(2.0);
            halley(step, slope, (a - x) + slope, bend)
        }
    })
}

/// The regularized lower incomplete gamma function
/// P(a, x) = 1/Γ(a) ∫₀ˣ tᵃ⁻¹ e⁻ᵗ dt.
///
/// This is the cumulative probability of a gamma distribution with shape a.
///
/// - **Special values**: 1 at x = ∞ and for a = 0; 0 at x = 0 and for a = ∞.
///   NaN for negative arguments, and where both are 0 or both are ∞.
/// - **Tested accuracy**: 1e-12 for 0.01 ≤ a, x ≤ 100; 1e-10 for
///   1e-10 ≤ a ≤ 1e6 within 25 standard deviations of the mean.
/// - **Method**: series, continued fraction and, for a ≥ 100, Temme's uniform
///   expansion or Gauss–Legendre integration of the tail (DLMF 8.2.4, 8.7.1,
///   8.9.2, 8.11.4, 8.12).
///
/// ```
/// use scoria_special::gammainc;
///
/// // For a = 1 this is 1 - exp(-x).
/// assert!((gammainc(1.0_f64, 2.0) - (1.0 - (-2.0_f64).exp())).abs() < 1e-15);
/// ```
pub fn gammainc<T: Real>(a: T, x: T) -> T {
    T::from_f64(regularized(a.to_f64(), x.to_f64()).map_or(f64::NAN, |t| t.0))
}

/// The regularized upper incomplete gamma function Q(a, x) = 1 − P(a, x),
/// accurate where it is small.
///
/// This is the survival function of a gamma distribution with shape a.
///
/// - **Special values**: one minus those of [`gammainc`], with NaN at the same
///   points.
/// - **Tested accuracy**: as [`gammainc`].
/// - **Method**: as [`gammainc`].
///
/// ```
/// use scoria_special::gammaincc;
///
/// assert!((gammaincc(1.0_f64, 50.0) / (-50.0_f64).exp() - 1.0).abs() < 1e-14);
/// ```
pub fn gammaincc<T: Real>(a: T, x: T) -> T {
    T::from_f64(regularized(a.to_f64(), x.to_f64()).map_or(f64::NAN, |t| t.1))
}

/// The inverse of [`gammainc`]: the x for which P(a, x) = p.
///
/// - **Special values**: 0 at p = 0 and ∞ at p = 1. NaN for p outside \[0, 1\],
///   for a < 0, and for a = 0 or a = ∞ with 0 < p < 1.
/// - **Tested accuracy**: 1e-11 for 0.3 ≤ a ≤ 100 and p ≥ 1e-10; 1e-9 for
///   0.03 ≤ a ≤ 3000 and p ≥ 1e-100. Where x is ill-conditioned, the accuracy
///   applies to P(a, x) instead.
/// - **Method**: bracketed Halley iteration on the logarithm of the smaller
///   tail.
///
/// ```
/// use scoria_special::gammaincinv;
///
/// // The median of a chi-squared distribution with 4 degrees of freedom.
/// let median = 2.0 * gammaincinv(2.0_f64, 0.5);
/// assert!((median - 3.3566939800333224).abs() < 1e-13);
/// ```
pub fn gammaincinv<T: Real>(a: T, p: T) -> T {
    let p = p.to_f64();
    T::from_f64(inverse(a.to_f64(), p, 1.0 - p))
}

/// The inverse of [`gammaincc`]: the x for which Q(a, x) = q. It resolves small
/// upper-tail probabilities.
///
/// - **Special values**: ∞ at q = 0 and 0 at q = 1; otherwise as
///   [`gammaincinv`].
/// - **Tested accuracy**: as [`gammaincinv`], in q.
/// - **Method**: as [`gammaincinv`].
///
/// ```
/// use scoria_special::gammainccinv;
///
/// // For a = 1 this is -ln(q).
/// assert!((gammainccinv(1.0_f64, 1e-100) + 1e-100_f64.ln()).abs() < 1e-12);
/// ```
pub fn gammainccinv<T: Real>(a: T, q: T) -> T {
    let q = q.to_f64();
    T::from_f64(inverse(a.to_f64(), 1.0 - q, q))
}
