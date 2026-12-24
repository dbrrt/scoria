//! Exponential, trigonometric, Dawson and Fresnel integrals.

use crate::coefficients::FACTORIAL;
use crate::coefficients_more::*;
use crate::digamma::digamma_f64;
use crate::util::{
    continued_fraction, cos_pi, fitted, high_part, polynomial, real_functions, sin_pi,
};
use scoria_core::Real;
use std::f64::consts::{EULER_GAMMA, FRAC_PI_2, PI};

/// 1 / (n n!) for n = first, first + step, ..., with the sign of `alternate`^k.
const fn reciprocal_terms<const N: usize>(first: usize, step: usize, alternate: f64) -> [f64; N] {
    let mut terms = [0.0; N];
    let (mut k, mut n, mut factorial, mut sign) = (0, 0, 1.0, 1.0);
    while k < N {
        let target = first + k * step;
        while n < target {
            n += 1;
            factorial *= n as f64;
        }
        terms[k] = sign / (n as f64 * factorial);
        sign *= alternate;
        k += 1;
    }
    terms
}

/// ln(x) + gamma + E1(x) = x - x^2 / (2 2!) + ..., DLMF 6.6.2, over x.
const EIN: [f64; 18] = reciprocal_terms(1, 1, -1.0);
/// Si(x) / x in x^2, DLMF 6.6.5.
const SI: [f64; 18] = reciprocal_terms(1, 2, -1.0);
/// (gamma + ln(x) - Ci(x)) / x^2 in x^2, DLMF 6.6.6.
const CIN: [f64; 18] = reciprocal_terms(2, 2, -1.0);
/// Shi(x) / x in x^2.
const SHI: [f64; 18] = reciprocal_terms(1, 2, 1.0);
/// (Chi(x) - gamma - ln(x)) / x^2 in x^2.
const CHIN: [f64; 18] = reciprocal_terms(2, 2, 1.0);

pub(crate) fn exp1_f64(x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return f64::INFINITY;
    }
    if x <= 1.0 {
        return x * polynomial(&EIN, x) - EULER_GAMMA - x.ln();
    }
    let scaled = if x < 2.0 {
        fitted(&EXP1_1_2, 1.0, 2.0, x)
    } else if x < 4.0 {
        fitted(&EXP1_2_4, 2.0, 4.0, x)
    } else if x < 8.0 {
        fitted(&EXP1_4_8, 4.0, 8.0, x)
    } else if x < 16.0 {
        fitted(&EXP1_8_16, 8.0, 16.0, x)
    } else {
        fitted(&EXP1_TAIL, 0.0, 1.0 / 16.0, 1.0 / x)
    };
    (-x).exp() * (scaled / x)
}

fn expi_f64(x: f64) -> f64 {
    if x < 0.0 {
        return -exp1_f64(-x);
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x == f64::INFINITY || x.is_nan() {
        return x;
    }
    if x < 1.0 {
        // The fit leaves out the logarithm and the zero.
        let distance = (x - EXPI_ROOT_HI) - EXPI_ROOT_LO;
        let relative = distance / EXPI_ROOT_HI;
        let ln = if relative.abs() < 0.25 { relative.ln_1p() } else { (x / EXPI_ROOT_HI).ln() };
        return ln + distance * fitted(&EXPI_0_1, 0.0, 1.0, x);
    }
    let scaled = if x < 2.0 {
        fitted(&EXPI_1_2, 1.0, 2.0, x)
    } else if x < 4.0 {
        fitted(&EXPI_2_4, 2.0, 4.0, x)
    } else if x < 8.0 {
        fitted(&EXPI_4_8, 4.0, 8.0, x)
    } else if x < 16.0 {
        fitted(&EXPI_8_16, 8.0, 16.0, x)
    } else if x < 32.0 {
        fitted(&EXPI_16_32, 16.0, 32.0, x)
    } else if x < 64.0 {
        fitted(&EXPI_32_64, 32.0, 64.0, x)
    } else {
        fitted(&EXPI_TAIL, 0.0, 1.0 / 64.0, 1.0 / x)
    };
    if x < 700.0 {
        x.exp() * (scaled / x)
    } else {
        // exp overflows before the quotient does.
        let half = (0.5 * x).exp();
        half * (scaled / x) * half
    }
}

fn expn_f64(n: u32, x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    match n {
        0 => return (-x).exp() / x,
        1 => return exp1_f64(x),
        _ => {}
    }
    let order = f64::from(n);
    if x == 0.0 {
        return 1.0 / (order - 1.0);
    }
    if x > 1.0 {
        if x > 750.0 {
            return 0.0;
        }
        // Even part of the continued fraction DLMF 8.19.17.
        let fraction =
            continued_fraction(x + order, |k| (-k * (order + k - 1.0), x + order + 2.0 * k));
        return (-x).exp() / fraction;
    }
    // DLMF 8.19.8. The term m = n - 1 carries the logarithm.
    let (mut power, mut sum) = (1.0, 0.0);
    for m in 0..20 {
        if m != n - 1 {
            sum += power / (order - 1.0 - f64::from(m));
        }
        power *= -x / f64::from(m + 1);
    }
    if n <= 170 {
        let lead = (-x).powi(n as i32 - 1) / FACTORIAL[n as usize - 1];
        sum += lead * (digamma_f64(order) - x.ln());
    }
    sum
}

/// (Si(x), Ci(|x|)).
fn sici_f64(x: f64) -> (f64, f64) {
    let z = x.abs();
    if z <= 4.0 {
        let z2 = z * z;
        let ci = EULER_GAMMA + z.ln() - z2 * polynomial(&CIN, z2);
        return (x * polynomial(&SI, z2), ci);
    }
    if z == f64::INFINITY {
        let ci = if x > 0.0 { 0.0 } else { f64::NAN };
        return (FRAC_PI_2.copysign(x), ci);
    }
    // Auxiliary functions, DLMF 6.2.17 to 6.2.20.
    let (f, g) = if z < 6.0 {
        (fitted(&SICI_F_4, 4.0, 6.0, z), fitted(&SICI_G_4, 4.0, 6.0, z))
    } else if z < 9.0 {
        (fitted(&SICI_F_6, 6.0, 9.0, z), fitted(&SICI_G_6, 6.0, 9.0, z))
    } else if z < 16.0 {
        (fitted(&SICI_F_9, 9.0, 16.0, z), fitted(&SICI_G_9, 9.0, 16.0, z))
    } else {
        let t = 1.0 / z / z;
        (fitted(&SICI_F_TAIL, 0.0, 1.0 / 256.0, t), fitted(&SICI_G_TAIL, 0.0, 1.0 / 256.0, t))
    };
    let (f, g) = (f / z, g / z / z);
    let (s, c) = z.sin_cos();
    ((FRAC_PI_2 - f * c - g * s).copysign(x), f * s - g * c)
}

/// (Shi(x), Chi(|x|)).
fn shichi_f64(x: f64) -> (f64, f64) {
    let z = x.abs();
    if z <= 4.0 {
        let z2 = z * z;
        let chi = EULER_GAMMA + z.ln() + z2 * polynomial(&CHIN, z2);
        return (x * polynomial(&SHI, z2), chi);
    }
    // DLMF 6.5.3 and 6.5.4.
    let (ei, e1) = (0.5 * expi_f64(z), 0.5 * exp1_f64(z));
    ((ei + e1).copysign(x), ei - e1)
}

fn dawsn_f64(x: f64) -> f64 {
    let z = x.abs();
    let value = if z < 1.0 {
        z * fitted(&DAWSN_0_1, 0.0, 1.0, z * z)
    } else if z < 2.0 {
        fitted(&DAWSN_1_2, 1.0, 2.0, z)
    } else if z < 3.0 {
        fitted(&DAWSN_2_3, 2.0, 3.0, z)
    } else if z < 5.0 {
        fitted(&DAWSN_3_5, 3.0, 5.0, z)
    } else if z < 8.0 {
        fitted(&DAWSN_5_8, 5.0, 8.0, z)
    } else {
        let t = 1.0 / z;
        t * fitted(&DAWSN_TAIL, 0.0, 1.0 / 64.0, t * t)
    };
    value.copysign(x)
}

/// (-1)^k / ((4k + 1 + 2 first) (2k + first)!): the Fresnel series of
/// DLMF 7.6.4 and 7.6.6 in (pi x^2 / 2)^2.
const fn fresnel_terms(first: usize) -> [f64; 16] {
    let mut terms = [0.0; 16];
    let (mut k, mut factorial, mut sign) = (0, 1.0, 1.0);
    while k < terms.len() {
        if k > 0 {
            factorial *= ((2 * k + first - 1) * (2 * k + first)) as f64;
        }
        terms[k] = sign / ((4 * k + 1 + 2 * first) as f64 * factorial);
        sign = -sign;
        k += 1;
    }
    terms
}
const FRESNEL_C: [f64; 16] = fresnel_terms(0);
const FRESNEL_S: [f64; 16] = fresnel_terms(1);

/// (S(x), C(x)).
fn fresnel_f64(x: f64) -> (f64, f64) {
    let z = x.abs();
    if z <= 1.5 {
        let u = FRAC_PI_2 * z * z;
        let u2 = u * u;
        return (x * (u * polynomial(&FRESNEL_S, u2)), x * polynomial(&FRESNEL_C, u2));
    }
    if z > 1e17 {
        return (0.5_f64.copysign(x), 0.5_f64.copysign(x));
    }
    let (f, g) = if z < 2.0 {
        (fitted(&FRESNEL_F_0, 1.5, 2.0, z), fitted(&FRESNEL_G_0, 1.5, 2.0, z))
    } else if z < 3.2 {
        (fitted(&FRESNEL_F_1, 2.0, 3.2, z), fitted(&FRESNEL_G_1, 2.0, 3.2, z))
    } else {
        let (t, end) = (z.powi(-4), 3.2_f64.powi(-4));
        (fitted(&FRESNEL_F_TAIL, 0.0, end, t), fitted(&FRESNEL_G_TAIL, 0.0, end, t))
    };
    // DLMF 7.5.3 and 7.5.4.
    let f = f / (PI * z);
    let g = g / (PI * z) / (PI * z) / z;
    // The angle is pi x^2 / 2. Reduce the exact high part of x^2 / 2 first.
    let high = high_part(z);
    let half_turns = (0.5 * high * high) % 2.0 + (0.5 * (z - high) * (z + high)) % 2.0;
    let (sin, cos) = (sin_pi(half_turns), cos_pi(half_turns));
    let s = 0.5 - f * cos - g * sin;
    let c = 0.5 + f * sin - g * cos;
    (s.copysign(x), c.copysign(x))
}

real_functions! {
    /// The exponential integral E₁(x) = ∫ₓ^∞ e⁻ᵗ / t dt.
    ///
    /// - **Special values**: ∞ at 0 and 0 at ∞; NaN for x < 0.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ x ≤ 50; 1e-12 for
    ///   1e-300 ≤ x ≤ 700.
    /// - **Method**: power series and Chebyshev fits of x eˣ E₁(x)
    ///   (DLMF 6.6.2, 6.12.1).
    ///
    /// ```
    /// use scoria_special::exp1;
    ///
    /// assert!((exp1(1.0_f64) - 0.21938393439552029).abs() < 1e-15);
    /// ```
    exp1(x) = exp1_f64;

    /// The exponential integral Ei(x), the principal value of
    /// ∫₋∞ˣ eᵗ / t dt.
    ///
    /// - **Special values**: −∞ at 0, 0 at −∞ and ∞ at ∞.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ |x| ≤ 50, including next to the
    ///   zero at 0.3725; 1e-12 for −700 ≤ x ≤ 715.
    /// - **Method**: Chebyshev fits, one of which factors out the zero, and
    ///   −[`exp1`]\(−x\) for x < 0 (DLMF 6.2.5, 6.12.2).
    ///
    /// ```
    /// use scoria_special::expi;
    ///
    /// assert!((expi(1.0_f64) - 1.8951178163559368).abs() < 1e-14);
    /// ```
    expi(x) = expi_f64;

    /// Dawson's integral F(x) = e^(−x²) ∫₀ˣ e^(t²) dt.
    ///
    /// - **Special values**: 0 at ±∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for
    ///   1e-300 ≤ |x| ≤ 1e300.
    /// - **Method**: Chebyshev fits, in 1/x² for large x (DLMF 7.2.5, 7.12.1).
    ///
    /// ```
    /// use scoria_special::dawsn;
    ///
    /// assert!((dawsn(1.0_f64) - 0.5380795069127684).abs() < 1e-15);
    /// ```
    dawsn(x) = dawsn_f64;
}

/// The generalized exponential integral Eₙ(x) = ∫₁^∞ e^(−xt) / tⁿ dt.
///
/// - **Special values**: 1 / (n − 1) at x = 0, and ∞ there for n ≤ 1; NaN for
///   x < 0.
/// - **Tested accuracy**: 1e-14 for n ≤ 20 and 1e-3 ≤ x ≤ 50; 1e-12 for
///   n ≤ 1000 and 1e-10 ≤ x ≤ 300.
/// - **Method**: power series up to 1, then a continued fraction (DLMF 8.19.8,
///   8.19.17).
///
/// ```
/// use scoria_special::expn;
///
/// assert_eq!(expn(3, 0.0_f64), 0.5);
/// ```
pub fn expn<T: Real>(n: u32, x: T) -> T {
    T::from_f64(expn_f64(n, x.to_f64()))
}

fn pair<T: Real>(values: (f64, f64)) -> (T, T) {
    (T::from_f64(values.0), T::from_f64(values.1))
}

/// The sine and cosine integrals (Si(x), Ci(x)).
///
/// For x < 0 the second result is the real part of Ci(x), which is Ci(|x|).
///
/// - **Special values**: (0, −∞) at 0; (π / 2, 0) at ∞ and (−π / 2, NaN) at −∞.
/// - **Tested accuracy**: 1e-14 for 1e-3 ≤ |x| ≤ 60; 1e-12 for
///   1e-300 ≤ x ≤ 1e9. For Ci it is relative to min(1, 1 / |x|) next to its
///   zeros.
/// - **Method**: power series up to 4, then Chebyshev fits of the auxiliary
///   functions (DLMF 6.6.5, 6.6.6, 6.2.17 to 6.2.20).
///
/// ```
/// use scoria_special::sici;
///
/// let (si, ci) = sici(1.0_f64);
/// assert!((si - 0.946083070367183).abs() < 1e-15);
/// assert!((ci - 0.33740392290096813).abs() < 1e-15);
/// ```
pub fn sici<T: Real>(x: T) -> (T, T) {
    pair(sici_f64(x.to_f64()))
}

/// The hyperbolic sine and cosine integrals (Shi(x), Chi(x)).
///
/// For x < 0 the second result is the real part of Chi(x), which is Chi(|x|).
///
/// - **Special values**: (0, −∞) at 0; (±∞, ∞) at ±∞.
/// - **Tested accuracy**: 1e-14 for 1e-3 ≤ |x| ≤ 50; 1e-12 for
///   1e-300 ≤ x ≤ 714. For Chi an absolute error of that size is allowed next to
///   its zero.
/// - **Method**: power series up to 4, then [`expi`] and [`exp1`]
///   (DLMF 6.5.3, 6.5.4).
///
/// ```
/// use scoria_special::shichi;
///
/// let (shi, chi) = shichi(1.0_f64);
/// assert!((shi - 1.0572508753757286).abs() < 1e-15);
/// assert!((chi - 0.8378669409802082).abs() < 1e-15);
/// ```
pub fn shichi<T: Real>(x: T) -> (T, T) {
    pair(shichi_f64(x.to_f64()))
}

/// The Fresnel integrals (S(x), C(x)) of sin(π t² / 2) and cos(π t² / 2) from 0
/// to x.
///
/// - **Special values**: (±1/2, ±1/2) at ±∞.
/// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for 1e-90 ≤ x ≤ 1e7.
/// - **Method**: power series up to 1.5, then Chebyshev fits of the auxiliary
///   functions with an exact reduction of the angle (DLMF 7.6.4, 7.6.6, 7.5.3,
///   7.5.4).
///
/// ```
/// use scoria_special::fresnel;
///
/// let (s, c) = fresnel(1.0_f64);
/// assert!((s - 0.4382591473903548).abs() < 1e-15);
/// assert!((c - 0.7798934003768228).abs() < 1e-15);
/// ```
pub fn fresnel<T: Real>(x: T) -> (T, T) {
    pair(fresnel_f64(x.to_f64()))
}
