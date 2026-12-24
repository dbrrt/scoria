//! Zeta functions and the dilogarithm.

use crate::coefficients_more::{
    DILOG_NEGATIVE, DILOG_POSITIVE, ZETA_0_2, ZETAC_2_4, ZETAC_4_8, ZETAC_8_16, ZETAC_16_32,
};
use crate::gamma::gamma_f64;
use crate::util::{fitted, ln_1p, real_functions, sin_pi, stirling_correction};
use std::f64::consts::{E, TAU};

const PI_SQUARED_OVER_6: f64 = 1.644_934_066_848_226_4;

/// zeta(x) - 1 for x >= 2.
fn zetac_large(x: f64) -> f64 {
    let scale = (-x).exp2();
    if x < 4.0 {
        scale * fitted(&ZETAC_2_4, 2.0, 4.0, x)
    } else if x < 8.0 {
        scale * fitted(&ZETAC_4_8, 4.0, 8.0, x)
    } else if x < 16.0 {
        scale * fitted(&ZETAC_8_16, 8.0, 16.0, x)
    } else if x < 32.0 {
        scale * fitted(&ZETAC_16_32, 16.0, 32.0, x)
    } else {
        (2..=7).rev().map(|n| f64::from(n).powf(-x)).sum()
    }
}

/// zeta(1 + d) for d >= -1, where d is exact.
fn zeta_from_pole(d: f64) -> f64 {
    let x = 1.0 + d;
    if x < 2.0 { fitted(&ZETA_0_2, 0.0, 2.0, x) / d } else { 1.0 + zetac_large(x) }
}

fn zeta_f64(x: f64) -> f64 {
    if x == 1.0 {
        return f64::INFINITY;
    }
    if x.is_nan() || x == f64::NEG_INFINITY {
        return f64::NAN;
    }
    if x >= 2.0 {
        return 1.0 + zetac_large(x);
    }
    if x >= 0.0 {
        return zeta_from_pole(x - 1.0);
    }
    // Reflection, DLMF 25.4.1, with z = 1 - x.
    let sine = sin_pi(0.5 * x);
    if sine == 0.0 {
        return 0.0;
    }
    let z = 1.0 - x;
    let factor = 2.0 * sine * zeta_from_pole(-x);
    if z < 150.0 {
        return factor * TAU.powf(-z) * gamma_f64(z);
    }
    // Stirling form of (2 pi)^-z gamma(z), in halves that do not overflow early.
    let half = (z / (TAU * E)).powf(0.5 * z);
    factor * (TAU / z).sqrt() * stirling_correction(z).exp() * half * half
}

fn zetac_f64(x: f64) -> f64 {
    if x >= 2.0 { zetac_large(x) } else { zeta_f64(x) - 1.0 }
}

/// B(2j) / (2j)! for j = 1..=12.
const BERNOULLI_RATIO: [f64; 12] = [
    1.0 / 12.0,
    -1.0 / 720.0,
    1.0 / 30_240.0,
    -1.0 / 1_209_600.0,
    1.0 / 47_900_160.0,
    -691.0 / 1_307_674_368_000.0,
    1.0 / 74_724_249_600.0,
    -3617.0 / 10_670_622_842_880_000.0,
    43_867.0 / 5_109_094_217_170_944_000.0,
    -174_611.0 / 802_857_662_698_291_200_000.0,
    77_683.0 / 14_101_100_039_391_805_440_000.0,
    -236_364_091.0 / 1_693_824_136_731_743_669_452_800_000.0,
];

/// sum of (q + k)^-s over k >= 0, for s > 1 and q > 0, by Euler-Maclaurin
/// summation (DLMF 25.11.5). The sum is relative to q^-s.
fn hurwitz_positive(s: f64, q: f64) -> f64 {
    if q > 1.0 && s * q.ln() > 800.0 {
        // Even the first term underflows.
        return 0.0;
    }
    // From here on, the correction terms shrink quickly.
    let start = 0.5 * s + 10.0;
    let (mut sum, mut w, mut k) = (0.0, q, 0.0);
    while w < start {
        let term = (q / w).powf(s);
        sum += term;
        if term < 1e-18 * sum {
            return sum * q.powf(-s);
        }
        k += 1.0;
        w = q + k;
    }
    let mut tail = 0.5;
    let mut factor = s / w;
    for (j, b) in BERNOULLI_RATIO.iter().enumerate() {
        tail += b * factor;
        let i = 2.0 * j as f64;
        factor *= ((s + i + 1.0) / w) * ((s + i + 2.0) / w);
    }
    // The integral comes last because it is the largest term.
    let ratio = if k == 0.0 { 1.0 } else { (q / w).powf(s) };
    (sum + ratio * tail + ratio * (w / (s - 1.0))) * q.powf(-s)
}

fn hurwitz_zeta_f64(s: f64, q: f64) -> f64 {
    if s.is_nan() || q.is_nan() || s < 1.0 {
        return f64::NAN;
    }
    if s == 1.0 {
        return f64::INFINITY;
    }
    if q > 0.0 {
        return if s == f64::INFINITY {
            // Only the first term can remain.
            if q < 1.0 { s } else { f64::from(u8::from(q == 1.0)) }
        } else if q == f64::INFINITY {
            0.0
        } else {
            hurwitz_positive(s, q)
        };
    }
    if q == q.floor() {
        return if q == f64::NEG_INFINITY { f64::NAN } else { f64::INFINITY };
    }
    if s != s.floor() || s == f64::INFINITY {
        return f64::NAN;
    }
    // The terms with a negative base run from -q down to 1 - f, where f is the
    // fractional part. Both f and 1 - f are exact unless q is tiny.
    let sign = if s % 2.0 == 0.0 { 1.0 } else { -1.0 };
    if q > -20.0 {
        let steps = -q.floor() as u32;
        let negative: f64 = (0..steps).rev().map(|k| (-(q + f64::from(k))).powf(-s)).sum();
        return hurwitz_positive(s, q + f64::from(steps)) + sign * negative;
    }
    let f = q - q.floor();
    let negative = hurwitz_positive(s, 1.0 - f) - hurwitz_positive(s, 1.0 - q);
    hurwitz_positive(s, f) + sign * negative
}

/// Li2(u) for -1 <= u <= 1/2.
fn dilog(u: f64) -> f64 {
    if u < 0.0 {
        u * fitted(&DILOG_NEGATIVE, -1.0, 0.0, u)
    } else {
        u * fitted(&DILOG_POSITIVE, 0.0, 0.5, u)
    }
}

fn spence_f64(z: f64) -> f64 {
    if z.is_nan() || z < 0.0 {
        f64::NAN
    } else if z == 0.0 {
        PI_SQUARED_OVER_6
    } else if z < 0.5 {
        // DLMF 25.12.6.
        PI_SQUARED_OVER_6 - z.ln() * ln_1p(-z) - dilog(z)
    } else if z <= 2.0 {
        dilog(1.0 - z)
    } else {
        // DLMF 25.12.4.
        let ln = (z - 1.0).ln();
        -PI_SQUARED_OVER_6 - 0.5 * ln * ln - dilog(1.0 / (1.0 - z))
    }
}

real_functions! {
    /// The Riemann zeta function ζ(x), continued to x < 1.
    ///
    /// - **Special values**: ∞ at 1, 0 at negative even integers, 1 at ∞ and NaN
    ///   at −∞.
    /// - **Tested accuracy**: 1e-14 for 0 ≤ x ≤ 30; 1e-12 for −200 < x ≤ 50.
    /// - **Method**: Chebyshev fits, the leading terms of the series, and
    ///   reflection (DLMF 25.2.1, 25.4.1).
    ///
    /// ```
    /// use scoria_special::zeta;
    ///
    /// assert!((zeta(2.0_f64) - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-15);
    /// ```
    zeta(x) = zeta_f64;

    /// ζ(x) − 1, accurate for large x.
    ///
    /// - **Special values**: ∞ at 1 and 0 at ∞.
    /// - **Tested accuracy**: 1e-14 for 0 ≤ x ≤ 30; 1e-12 for −200 < x ≤ 900.
    ///   For x < 1 an absolute error of that size is allowed where the result is
    ///   small.
    /// - **Method**: as [`zeta`].
    ///
    /// ```
    /// use scoria_special::zetac;
    ///
    /// assert!((zetac(100.0_f64) / 2.0_f64.powi(-100) - 1.0).abs() < 1e-14);
    /// ```
    zetac(x) = zetac_f64;

    /// The Hurwitz zeta function: the sum of (q + k)⁻ˣ over k ≥ 0. This is
    /// SciPy's `zeta(x, q)`.
    ///
    /// - **Special values**: ∞ at x = 1 and where q is zero or a negative
    ///   integer. NaN for x < 1, and for negative q unless x is an integer.
    /// - **Tested accuracy**: 1e-14 for 1.01 ≤ x ≤ 21 and 0.1 ≤ q ≤ 100; 1e-12
    ///   for 1 + 1e-6 ≤ x ≤ 32 and 1e-3 ≤ q ≤ 1e6.
    /// - **Method**: Euler–Maclaurin summation (DLMF 25.11.5).
    ///
    /// ```
    /// use scoria_special::{hurwitz_zeta, zeta};
    ///
    /// assert!((hurwitz_zeta(3.0_f64, 2.0) - (zeta(3.0) - 1.0)).abs() < 1e-15);
    /// ```
    hurwitz_zeta(x, q) = hurwitz_zeta_f64;

    /// Spence's function, the dilogarithm Li₂(1 − z).
    ///
    /// - **Special values**: π² / 6 at 0 and 0 at 1; NaN for z < 0. At ∞ it is
    ///   −∞, where SciPy returns NaN.
    /// - **Tested accuracy**: 1e-14 for 0 < z ≤ 1e3; 1e-12 for
    ///   1e-300 ≤ z ≤ 1e300 and next to z = 1.
    /// - **Method**: Chebyshev fits and the reflection and inversion formulas
    ///   (DLMF 25.12.4, 25.12.6).
    ///
    /// ```
    /// use scoria_special::spence;
    ///
    /// assert!((spence(2.0_f64) + std::f64::consts::PI.powi(2) / 12.0).abs() < 1e-15);
    /// ```
    spence(z) = spence_f64;
}
