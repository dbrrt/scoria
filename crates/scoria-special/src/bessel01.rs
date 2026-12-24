//! Bessel functions of orders 0 and 1.

use crate::coefficients_more::*;
use crate::util::{fitted, polynomial, real_functions};
use std::f64::consts::{FRAC_2_PI, PI};

/// (J0(x), Y0(x)) or (J1(x), Y1(x)) for x > 8, from DLMF 10.17.3 and 10.17.4
/// with fitted P and Q.
fn oscillating(x: f64, first_order: bool) -> (f64, f64) {
    if x == f64::INFINITY {
        return (0.0, 0.0);
    }
    let t = 1.0 / x / x;
    let on_tail = |c: &[f64]| fitted(c, 0.0, 1.0 / 64.0, t);
    let (sin, cos) = x.sin_cos();
    // sqrt(2) times the cosine and sine of the phase x - (n / 2 + 1 / 4) pi.
    let (p, q, c, s) = if first_order {
        (on_tail(&P1), on_tail(&Q1) / x, sin - cos, -sin - cos)
    } else {
        (on_tail(&P0), on_tail(&Q0) / x, cos + sin, sin - cos)
    };
    let amplitude = 1.0 / (PI * x).sqrt();
    (amplitude * (p * c - q * s), amplitude * (p * s + q * c))
}

fn j0_f64(x: f64) -> f64 {
    let x = x.abs();
    if x <= 4.0 {
        fitted(&J0_0_4, 0.0, 16.0, x * x)
    } else if x <= 8.0 {
        fitted(&J0_4_8, 4.0, 8.0, x)
    } else {
        oscillating(x, false).0
    }
}

fn j1_f64(x: f64) -> f64 {
    let z = x.abs();
    let value = if z <= 4.0 {
        z * fitted(&J1_0_4, 0.0, 16.0, z * z)
    } else if z <= 8.0 {
        fitted(&J1_4_8, 4.0, 8.0, z)
    } else {
        oscillating(z, true).0
    };
    if x.is_sign_negative() { -value } else { value }
}

fn y0_f64(x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else if x <= 4.0 {
        // DLMF 10.8.2.
        FRAC_2_PI * x.ln() * j0_f64(x) + fitted(&Y0_0_4, 0.0, 16.0, x * x)
    } else if x <= 8.0 {
        fitted(&Y0_4_8, 4.0, 8.0, x)
    } else {
        oscillating(x, false).1
    }
}

fn y1_f64(x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else if x <= 4.0 {
        FRAC_2_PI * (x.ln() * j1_f64(x) - 1.0 / x) + x * fitted(&Y1_0_4, 0.0, 16.0, x * x)
    } else if x <= 8.0 {
        fitted(&Y1_4_8, 4.0, 8.0, x)
    } else {
        oscillating(x, true).1
    }
}

/// Up to here the power series of I is used. All its terms are positive.
const I_SERIES_MAX: f64 = 8.0;

/// e^exponent * factor, where the exponential alone may overflow.
fn times_exp(factor: f64, exponent: f64) -> f64 {
    let half = (0.5 * exponent).exp();
    factor * half * half
}

/// sqrt(x) e^-x I(x) for x > 8.
fn i_scaled(x: f64, middle: &[f64], tail: &[f64]) -> f64 {
    if x < 16.0 { fitted(middle, 8.0, 16.0, x) } else { fitted(tail, 0.0, 1.0 / 16.0, 1.0 / x) }
}

fn i0_f64(x: f64) -> f64 {
    let z = x.abs();
    if z <= I_SERIES_MAX {
        polynomial(&I0_SERIES, 0.25 * z * z)
    } else if z == f64::INFINITY {
        z
    } else {
        times_exp(i_scaled(z, &I0E_8_16, &I0E_TAIL) / z.sqrt(), z)
    }
}

fn i0e_f64(x: f64) -> f64 {
    let z = x.abs();
    if z <= I_SERIES_MAX {
        (-z).exp() * i0_f64(z)
    } else {
        i_scaled(z, &I0E_8_16, &I0E_TAIL) / z.sqrt()
    }
}

fn i1_f64(x: f64) -> f64 {
    let z = x.abs();
    let value = if z <= I_SERIES_MAX {
        0.5 * z * polynomial(&I1_SERIES, 0.25 * z * z)
    } else if z == f64::INFINITY {
        z
    } else {
        times_exp(i_scaled(z, &I1E_8_16, &I1E_TAIL) / z.sqrt(), z)
    };
    if x.is_sign_negative() { -value } else { value }
}

fn i1e_f64(x: f64) -> f64 {
    let z = x.abs();
    let value = if z <= I_SERIES_MAX {
        (-z).exp() * i1_f64(z)
    } else {
        i_scaled(z, &I1E_8_16, &I1E_TAIL) / z.sqrt()
    };
    if x.is_sign_negative() { -value } else { value }
}

/// K0(x) for 0 < x <= 1, DLMF 10.31.2.
fn k0_small(x: f64) -> f64 {
    let z = 0.25 * x * x;
    polynomial(&K0_SERIES, z) - (0.5 * x).ln() * polynomial(&I0_SERIES[..12], z)
}

/// K1(x) for 0 < x <= 1, DLMF 10.31.1.
fn k1_small(x: f64) -> f64 {
    let z = 0.25 * x * x;
    let regular = (0.5 * x).ln() * polynomial(&I1_SERIES[..12], z) - polynomial(&K1_SERIES, z);
    1.0 / x + 0.5 * x * regular
}

/// e^x K(x) for x > 1, from fits of sqrt(x) e^x K(x).
fn k_scaled(x: f64, fits: [&[f64]; 4]) -> f64 {
    let scaled = if x < 2.0 {
        fitted(fits[0], 1.0, 2.0, x)
    } else if x < 4.0 {
        fitted(fits[1], 2.0, 4.0, x)
    } else if x < 8.0 {
        fitted(fits[2], 4.0, 8.0, x)
    } else {
        fitted(fits[3], 0.0, 1.0 / 8.0, 1.0 / x)
    };
    scaled / x.sqrt()
}

/// K(x), or e^x K(x) if `scaled`, on the whole domain.
fn k_any(x: f64, scaled: bool, small: fn(f64) -> f64, fits: [&[f64]; 4]) -> f64 {
    if x.is_nan() || x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        f64::INFINITY
    } else if x <= 1.0 {
        if scaled { x.exp() * small(x) } else { small(x) }
    } else if scaled {
        k_scaled(x, fits)
    } else {
        times_exp(k_scaled(x, fits), -x)
    }
}

const K0_FITS: [&[f64]; 4] = [&K0E_1_2, &K0E_2_4, &K0E_4_8, &K0E_TAIL];
const K1_FITS: [&[f64]; 4] = [&K1E_1_2, &K1E_2_4, &K1E_4_8, &K1E_TAIL];

real_functions! {
    /// The Bessel function of the first kind J₀(x).
    ///
    /// - **Special values**: 0 at ±∞, where SciPy returns NaN.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 60; 1e-12 for |x| ≤ 1e8, relative
    ///   to the amplitude √(2 / (π x)) for x ≥ 1.
    /// - **Method**: Chebyshev fits, of the modulus terms for x > 8
    ///   (DLMF 10.17.3).
    ///
    /// ```
    /// use scoria_special::j0;
    ///
    /// assert!((j0(1.0_f64) - 0.7651976865579666).abs() < 1e-15);
    /// ```
    j0(x) = j0_f64;

    /// The Bessel function of the first kind J₁(x).
    ///
    /// - **Special values**: 0 at ±∞, where SciPy returns NaN.
    /// - **Tested accuracy**: as [`j0`].
    /// - **Method**: as [`j0`].
    ///
    /// ```
    /// use scoria_special::j1;
    ///
    /// assert!((j1(1.0_f64) - 0.4400505857449335).abs() < 1e-15);
    /// ```
    j1(x) = j1_f64;

    /// The Bessel function of the second kind Y₀(x).
    ///
    /// - **Special values**: −∞ at 0; 0 at ∞, where SciPy returns NaN; NaN for
    ///   x < 0.
    /// - **Tested accuracy**: as [`j0`], for x > 0.
    /// - **Method**: as [`j0`], with the logarithm split off for small x
    ///   (DLMF 10.8.2).
    ///
    /// ```
    /// use scoria_special::y0;
    ///
    /// assert!((y0(1.0_f64) - 0.08825696421567698).abs() < 1e-15);
    /// ```
    y0(x) = y0_f64;

    /// The Bessel function of the second kind Y₁(x).
    ///
    /// - **Special values**: as [`y0`].
    /// - **Tested accuracy**: as [`y0`].
    /// - **Method**: as [`y0`].
    ///
    /// ```
    /// use scoria_special::y1;
    ///
    /// assert!((y1(1.0_f64) + 0.7812128213002887).abs() < 1e-15);
    /// ```
    y1(x) = y1_f64;

    /// The modified Bessel function of the first kind I₀(x).
    ///
    /// - **Special values**: ∞ at ±∞, where SciPy returns NaN.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for |x| ≤ 700.
    /// - **Method**: power series, then Chebyshev fits of √x e⁻ˣ I₀(x)
    ///   (DLMF 10.25.2, 10.40.1).
    ///
    /// ```
    /// use scoria_special::i0;
    ///
    /// assert!((i0(1.0_f64) - 1.2660658777520084).abs() < 1e-15);
    /// ```
    i0(x) = i0_f64;

    /// The scaled function e^(−|x|) I₀(x), which does not overflow.
    ///
    /// - **Special values**: 0 at ±∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for |x| ≤ 1e100.
    /// - **Method**: as [`i0`].
    ///
    /// ```
    /// use scoria_special::i0e;
    ///
    /// assert!((i0e(1e4_f64) - 0.003989472674604732).abs() < 1e-15);
    /// ```
    i0e(x) = i0e_f64;

    /// The modified Bessel function of the first kind I₁(x).
    ///
    /// - **Special values**: ±∞ at ±∞, where SciPy returns NaN.
    /// - **Tested accuracy**: as [`i0`].
    /// - **Method**: as [`i0`].
    ///
    /// ```
    /// use scoria_special::i1;
    ///
    /// assert!((i1(1.0_f64) - 0.565159103992485).abs() < 1e-15);
    /// ```
    i1(x) = i1_f64;

    /// The scaled function e^(−|x|) I₁(x), which does not overflow.
    ///
    /// - **Special values**: 0 at ±∞.
    /// - **Tested accuracy**: as [`i0e`].
    /// - **Method**: as [`i0`].
    ///
    /// ```
    /// use scoria_special::i1e;
    ///
    /// assert_eq!(i1e(-2.0_f64), -i1e(2.0_f64));
    /// ```
    i1e(x) = i1e_f64;

    /// The modified Bessel function of the second kind K₀(x).
    ///
    /// - **Special values**: ∞ at 0 and 0 at ∞; NaN for x < 0.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ x ≤ 30; 1e-12 for
    ///   1e-300 ≤ x ≤ 700.
    /// - **Method**: power series, then Chebyshev fits of √x eˣ K₀(x)
    ///   (DLMF 10.31.2, 10.40.2).
    ///
    /// ```
    /// use scoria_special::k0;
    ///
    /// assert!((k0(1.0_f64) - 0.42102443824070834).abs() < 1e-15);
    /// ```
    k0(x) = |x| k_any(x, false, k0_small, K0_FITS);

    /// The scaled function eˣ K₀(x), which does not underflow.
    ///
    /// - **Special values**: as [`k0`].
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ x ≤ 30; 1e-12 for
    ///   1e-300 ≤ x ≤ 1e100.
    /// - **Method**: as [`k0`].
    ///
    /// ```
    /// use scoria_special::k0e;
    ///
    /// assert!((k0e(1e4_f64) - 0.012532984717699286).abs() < 1e-15);
    /// ```
    k0e(x) = |x| k_any(x, true, k0_small, K0_FITS);

    /// The modified Bessel function of the second kind K₁(x).
    ///
    /// - **Special values**: as [`k0`].
    /// - **Tested accuracy**: as [`k0`].
    /// - **Method**: as [`k0`] (DLMF 10.31.1).
    ///
    /// ```
    /// use scoria_special::k1;
    ///
    /// assert!((k1(1.0_f64) - 0.6019072301972346).abs() < 1e-15);
    /// ```
    k1(x) = |x| k_any(x, false, k1_small, K1_FITS);

    /// The scaled function eˣ K₁(x), which does not underflow.
    ///
    /// - **Special values**: as [`k0`].
    /// - **Tested accuracy**: as [`k0e`].
    /// - **Method**: as [`k1`].
    ///
    /// ```
    /// use scoria_special::{k1, k1e};
    ///
    /// assert!((k1e(2.0_f64) / (k1(2.0) * 2.0_f64.exp()) - 1.0).abs() < 1e-15);
    /// ```
    k1e(x) = |x| k_any(x, true, k1_small, K1_FITS);
}
