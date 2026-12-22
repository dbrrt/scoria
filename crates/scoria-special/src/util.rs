//! Numerical helpers shared by the kernels.

use std::f64::consts::PI;

/// Evaluates a Chebyshev series fitted on `[lo, hi]` by Clenshaw recurrence.
pub(crate) fn chebyshev(coefficients: &[f64], lo: f64, hi: f64, x: f64) -> f64 {
    let t = ((x - lo) - (hi - x)) / (hi - lo);
    let (mut b1, mut b2) = (0.0, 0.0);
    for &c in coefficients[1..].iter().rev() {
        (b1, b2) = (2.0 * t * b1 - b2 + c, b1);
    }
    t * b1 - b2 + coefficients[0]
}

/// sin(pi x) for finite x. The argument reduction is exact.
pub(crate) fn sin_pi(x: f64) -> f64 {
    let x = x % 2.0;
    let nearest = x.round();
    let s = (PI * (x - nearest)).sin();
    if nearest.abs() == 1.0 { -s } else { s }
}

/// cot(pi x) for finite x. The argument reduction is exact.
pub(crate) fn cot_pi(x: f64) -> f64 {
    1.0 / (PI * (x - x.round())).tan()
}

/// Whether x is a pole of gamma: zero or a negative integer.
pub(crate) fn is_gamma_pole(x: f64) -> bool {
    x <= 0.0 && x.is_finite() && x == x.floor()
}

/// Stirling series remainder: ln(gamma(x)) - ((x - 1/2) ln x - x + ln(2 pi) / 2).
///
/// For x >= 10 the truncation error is below 1e-17. Source: DLMF 5.11.1.
pub(crate) fn stirling_correction(x: f64) -> f64 {
    // B(2k) / (2k (2k - 1)) for k = 1..=8
    const C: [f64; 8] = [
        1.0 / 12.0,
        -1.0 / 360.0,
        1.0 / 1260.0,
        -1.0 / 1680.0,
        1.0 / 1188.0,
        -691.0 / 360_360.0,
        1.0 / 156.0,
        -3617.0 / 122_400.0,
    ];
    let z = 1.0 / x;
    let z2 = z * z;
    C.iter().rev().fold(0.0, |sum, c| sum * z2 + c) * z
}
